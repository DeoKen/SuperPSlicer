#include "GradualInfill.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include <oneapi/tbb/blocked_range.h>
#include <oneapi/tbb/parallel_for.h>

#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/ShortestPath.hpp"

namespace Slic3r {

Polylines gradual_infill_cut(const Polylines &lines, const ExPolygons &area, bool inside)
{
    const Lines    segments = to_lines(lines);
    const Polygons polygons = to_polygons(area);
    return chain_lines(inside ? intersection_ln(segments, polygons) : diff_ln(segments, polygons), SCALED_EPSILON);
}

// Distance of the lines of a sparse infill pattern relative to parallel lines of the same density: the patterns that print
// lines of two or three directions in a layer have to space them further.
static double pattern_gap_factor(InfillPattern pattern)
{
    switch (pattern) {
    case ipRectilinear:
    case ipAlignedRectilinear:
    case ipMonotonic:
    case ipMonotonicLines:
    case ipLine:
    case ipZigZag:
    case ipArches:
        return 1.;
    case ipTriangles:
    case ipStars:
    case ipCubic:
    case ipAdaptiveCubic:
    case ipSupportCubic:
        return 3.;
    default:
        return 2.;
    }
}

// Parallel lines, turned by 90 degrees in every other layer (Fill::_layer_angle()).
static bool pattern_alternates(InfillPattern pattern)
{
    return pattern == ipRectilinear || pattern == ipMonotonic || pattern == ipMonotonicLines || pattern == ipLine || pattern == ipZigZag;
}

std::vector<double> gradual_infill_densities(const PrintRegionConfig &config)
{
    const double base = config.fill_density.value;
    const double top  = config.gradual_infill_density.value;
    // The lightning infill has its own branches below the tops.
    if (! config.gradual_infill || base <= 0. || base >= 100. || top <= 0. || top >= 100. || config.fill_pattern == ipLightning)
        return {};
    // How many times wider the gaps of the sparse infill are.
    const double ratio = top * pattern_gap_factor(config.fill_pattern) / base;
    if (ratio < 1.25)
        return {};
    // No more steps than useful: each at least about 1.4 times denser than the one below.
    const int steps = std::clamp(int(std::ceil(std::log(ratio) / std::log(1.4) - EPSILON)), 1, std::max(1, config.gradual_infill_steps.value));
    std::vector<double> out;
    for (int i = 0; i < steps; ++ i)
        out.emplace_back(top * std::pow(ratio, - double(i) / steps));
    return out;
}

std::vector<GradualInfillArea> gradual_infill_areas(
    const PrintRegionConfig &config, const ExPolygons &internal, const std::vector<GradualInfillTop> &tops, double spacing)
{
    std::vector<GradualInfillArea> out;
    const std::vector<double>      densities   = gradual_infill_densities(config);
    const double                   step_height = config.gradual_infill_step_height.value;
    if (densities.empty() || internal.empty() || tops.empty() || step_height <= 0.)
        return out;

    const double base_gap = pattern_gap_factor(config.fill_pattern) * spacing * 100. / config.fill_density.value;
    const auto   gap      = [&densities, spacing, base_gap](size_t step) { return step < densities.size() ? spacing * 100. / densities[step] : base_gap; };

    // Every island on its own, so that a step does not spread through a wall.
    std::vector<ExPolygons> steps(densities.size());
    for (const ExPolygon &island : internal) {
        const BoundingBox bbox = get_extents(island);
        Polygons          tops_above;
        ExPolygons        done;
        double            margin = 0.;
        for (size_t step = 0; step < densities.size(); ++ step) {
            for (const GradualInfillTop &top : tops)
                if (top.bottom_z >= double(step) * step_height - EPSILON && top.bottom_z < double(step + 1) * step_height - EPSILON)
                    for (const Polygon &p : top.polygons)
                        if (get_extents(p).overlap(bbox))
                            tops_above.emplace_back(p);
            // The lines end on the wider area of the step below, not in the air.
            margin += 0.5 * gap(step + 1);
            // The bridges of the top are anchored to a line next to the top, it has to be a line of the first step.
            if (step == 0)
                margin = std::max(margin, gap(0) + spacing);
            if (tops_above.empty())
                continue;
            const Polygons below = intersection(tops_above, island);
            if (below.empty())
                continue;
            ExPolygons area = intersection_ex(expand(below, scaled<float>(margin)), ExPolygons{ island });
            if (! done.empty())
                area = union_ex(area, done);
            // Leave no strips of sparse infill narrower than its gap between the step and the walls.
            if (const ExPolygons rest = diff_ex(ExPolygons{ island }, area); ! rest.empty()) {
                // The slivers first, a wide opening may turn them into large areas.
                const ExPolygons wide   = opening_ex(opening_ex(rest, scaled<float>(0.5 * spacing)), scaled<float>(0.5 * base_gap));
                const ExPolygons strips = diff_ex(rest, wide);
                if (const ExPolygons near_strips = intersection_ex(strips, offset_ex(area, scaled<float>(base_gap))); ! near_strips.empty())
                    area = intersection_ex(closing_ex(union_ex(area, near_strips), scaled<float>(0.05)), ExPolygons{ island });
            }
            append(steps[step], done.empty() ? area : diff_ex(area, done));
            done = std::move(area);
        }
    }
    for (size_t step = 0; step < steps.size(); ++ step)
        if (! steps[step].empty())
            out.push_back({ int(step), std::move(steps[step]) });
    return out;
}

void align_gradual_infill_tops(std::vector<GradualInfillTop> &tops, double max_shift, double max_distance)
{
    // From the highest top down, the upper tops are aligned already.
    std::stable_sort(tops.begin(), tops.end(), [](const GradualInfillTop &l, const GradualInfillTop &r) { return l.bottom_z > r.bottom_z; });
    std::vector<BoundingBox> bboxes;
    std::vector<double>      bottoms;
    for (size_t i = 0; i < tops.size(); ++ i) {
        GradualInfillTop &top    = tops[i];
        const double      bottom = top.bottom_z;
        BoundingBox       bbox   = get_extents(top.polygons);
        bboxes.emplace_back(bbox);
        bottoms.emplace_back(bottom);
        bbox.offset(scaled<double>(max_distance));
        Polygons expanded;
        for (size_t j = i; j > 0 && bottoms[j - 1] < bottom + max_shift + EPSILON; -- j) {
            const GradualInfillTop &upper = tops[j - 1];
            if (upper.bottom_z < top.bottom_z + EPSILON || upper.bottom_z > bottom + max_shift + EPSILON || ! bboxes[j - 1].overlap(bbox))
                continue;
            if (expanded.empty())
                expanded = expand(top.polygons, scaled<float>(max_distance));
            if (! intersection(expanded, upper.polygons).empty())
                top.bottom_z = upper.bottom_z;
        }
    }
}

// Solid infill that grows out over the sparse infill by more than a line per layer (rounded pockets, gently sloping tops).
// bridge_over_infill() makes no bridges there, as the solid infill of the layer below carries most of it.
// Not right next to and a little above one of the other tops, whose first step reaches there.
static void add_growing_tops(const LayerPtrs &layers, std::vector<GradualInfillTop> &tops, double max_shift, double max_distance)
{
    std::vector<Polygons> growing(layers.size());
    tbb::parallel_for(tbb::blocked_range<size_t>(1, layers.size()), [&layers, &tops, &growing, max_shift, max_distance](const tbb::blocked_range<size_t> &range) {
        for (size_t layer_id = range.begin(); layer_id < range.end(); ++ layer_id) {
            Polygons solid, sparse;
            for (const LayerRegion *layerm : layers[layer_id]->regions())
                if (! gradual_infill_densities(layerm->region().config()).empty())
                    for (const Surface &surface : layerm->fill_surfaces())
                        if (surface.surface_type == stInternalSolid || surface.surface_type == stTop)
                            polygons_append(solid, to_polygons(surface.expolygon));
            if (solid.empty())
                continue;
            for (const LayerRegion *layerm : layers[layer_id - 1]->regions())
                polygons_append(sparse, to_polygons(layerm->fill_surfaces().filter_by_types({ stInternal, stInternalVoid })));
            const float line = float(layers[layer_id]->regions().front()->flow(frSolidInfill).scaled_spacing());
            // Without the line next to the walls and to the solid infill below, without slivers and tiny overhangs (the same limit as
            // in bridge_over_infill()).
            ExPolygons overhangs = opening_ex(intersection_ex(solid, shrink(union_safety_offset(sparse), line)), 0.25f * line);
            if (overhangs.empty())
                continue;
            const double bottom_z = layers[layer_id]->bottom_z();
            Polygons     covered;
            for (const GradualInfillTop &top : tops)
                if (top.bottom_z > bottom_z - max_shift - EPSILON && top.bottom_z < bottom_z + EPSILON)
                    polygons_append(covered, top.polygons);
            if (! covered.empty())
                overhangs = opening_ex(diff_ex(overhangs, expand(union_(covered), scaled<float>(0.5 * max_distance))), 0.25f * line);
            for (const ExPolygon &unsupported : overhangs)
                if (unsupported.area() > 9. * line * line)
                    polygons_append(growing[layer_id], intersection(expand(to_polygons(unsupported), line), solid));
        }
    });
    for (size_t layer_id = 1; layer_id < layers.size(); ++ layer_id)
        if (! growing[layer_id].empty())
            tops.push_back({ layers[layer_id]->bottom_z(), std::move(growing[layer_id]) });
}

void PrintObject::prepare_gradual_infill(std::vector<GradualInfillTop> tops)
{
    bool   enabled   = false;
    double max_shift = std::numeric_limits<double>::max(), max_distance = 0.;
    for (size_t region_id = 0; region_id < this->num_printing_regions(); ++ region_id) {
        const PrintRegion &region = this->printing_region(region_id);
        if (const std::vector<double> densities = gradual_infill_densities(region.config()); ! densities.empty()) {
            enabled      = true;
            // Half a step is left for the lines right below the top.
            max_shift    = std::min(max_shift, 0.5 * region.config().gradual_infill_step_height.value);
            max_distance = std::max(max_distance, 2. * region.flow(*this, frInfill, m_config.layer_height, false).spacing() * 100. / densities.front());
        }
    }
    if (enabled) {
        add_growing_tops(m_layers, tops, max_shift, max_distance);
        align_gradual_infill_tops(tops, max_shift, max_distance);
    }
    tbb::parallel_for(tbb::blocked_range<size_t>(0, m_layers.size()), [this, &tops, enabled](const tbb::blocked_range<size_t> &range) {
        for (size_t layer_id = range.begin(); layer_id < range.end(); ++ layer_id) {
            m_print->throw_if_canceled();
            Layer &layer = *m_layers[layer_id];
            for (LayerRegion *layerm : layer.regions()) {
                layerm->m_gradual_infill.clear();
                if (! enabled)
                    continue;
                const PrintRegionConfig &config = layerm->region().config();
                const double             height = double(gradual_infill_densities(config).size()) * config.gradual_infill_step_height.value;
                // The lowest step is turned by 90 degrees to the fill angle. If the lines in the layer below are too, it starts one layer later.
                const bool               parallel_below = layer_id > 0 && ((layer_id - 1) & 1) == 1 && pattern_alternates(config.fill_pattern);
                std::vector<GradualInfillTop> above;
                for (const GradualInfillTop &top : tops)
                    if (const double distance = top.bottom_z - layer.print_z; distance > - EPSILON && distance < height - EPSILON &&
                        ! (parallel_below && top.bottom_z - m_layers[layer_id - 1]->print_z >= height - EPSILON))
                        above.push_back({ std::max(0., distance), top.polygons });
                if (! above.empty())
                    layerm->m_gradual_infill = gradual_infill_areas(config, to_expolygons(layerm->fill_surfaces().filter_by_type(stInternal)), above,
                        layerm->region().flow(*this, frInfill, m_config.layer_height, false).spacing());
            }
        }
    });
}

} // namespace Slic3r
