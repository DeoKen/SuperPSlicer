#include "FillArches.hpp"

#include <algorithm>
#include <cmath>
#include <map>

#include <oneapi/tbb/blocked_range.h>
#include <oneapi/tbb/parallel_for.h>

#include "GradualInfill.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/ShortestPath.hpp"

namespace Slic3r {

namespace {

struct Interval { double lo, hi; };
// Intervals per line, sorted.
using Chords = std::map<int, std::vector<Interval>>;

// A piece of a line that moves with every layer down to its wall: -1 to the lower end of the line, 1 to the upper end.
struct Piece { double lo, hi; int dir; };
using Pieces = std::map<int, std::vector<Piece>>;

// Parts of the lines (parallel to the x axis after turning by -angle, at k * distance) inside of disjoint polygons.
Chords chords(const Polygons &polygons, double angle, double distance)
{
    std::map<int, std::vector<double>> crossings;
    const double c = std::cos(angle), s = std::sin(angle);
    for (const Polygon &polygon : polygons)
        for (size_t i = 0; i < polygon.points.size(); ++ i) {
            const Vec2d a = polygon.points[i].cast<double>(), b = polygon.points[i + 1 == polygon.points.size() ? 0 : i + 1].cast<double>();
            Vec2d       p(c * a.x() + s * a.y(), c * a.y() - s * a.x()), q(c * b.x() + s * b.y(), c * b.y() - s * b.x());
            if (p.y() > q.y())
                std::swap(p, q);
            // Lines with p.y <= y < q.y, so that a line through a point crosses once.
            for (int k = int(std::ceil(p.y() / distance)); k * distance < q.y(); ++ k)
                crossings[k].emplace_back(p.x() + (q.x() - p.x()) * (k * distance - p.y()) / (q.y() - p.y()));
        }
    Chords out;
    for (auto &[k, x] : crossings) {
        std::sort(x.begin(), x.end());
        for (size_t i = 0; i + 1 < x.size(); i += 2)
            if (x[i + 1] > x[i])
                out[k].push_back({ x[i], x[i + 1] });
    }
    return out;
}

const std::vector<Interval>& at(const Chords &chords, int k)
{
    static const std::vector<Interval> empty;
    const auto it = chords.find(k);
    return it == chords.end() ? empty : it->second;
}

// Joins the overlapping pieces of the same direction.
void merge(std::vector<Piece> &pieces)
{
    std::sort(pieces.begin(), pieces.end(), [](const Piece &l, const Piece &r) { return l.dir < r.dir || (l.dir == r.dir && l.lo < r.lo); });
    std::vector<Piece> out;
    for (const Piece &p : pieces)
        if (! out.empty() && out.back().dir == p.dir && p.lo <= out.back().hi + SCALED_EPSILON)
            out.back().hi = std::max(out.back().hi, p.hi);
        else
            out.emplace_back(p);
    pieces = std::move(out);
}

} // namespace

std::vector<Polylines> arches_infill(const std::vector<ArchesLayer> &layers, double angle, double distance, double min_length)
{
    std::vector<Polylines> out(layers.size());
    std::vector<Chords>    area(layers.size()), free(layers.size()), load(layers.size());
    tbb::parallel_for(tbb::blocked_range<size_t>(0, layers.size()), [&](const tbb::blocked_range<size_t> &range) {
        for (size_t i = range.begin(); i < range.end(); ++ i) {
            area[i] = chords(layers[i].area, angle, distance);
            free[i] = chords(layers[i].free, angle, distance);
            load[i] = chords(layers[i].load, angle, distance);
        }
    });

    // A leaning piece below a top that is not next to a wall is at least this long.
    const double min_piece = 3. * min_length;
    const double c = std::cos(angle), s = std::sin(angle);
    Pieces       above;
    for (int layer_id = int(layers.size()) - 1; layer_id >= 0; -- layer_id) {
        Pieces pieces;
        // 45 degrees: every end moves by the height of the layer above.
        const double shift = layer_id + 1 < int(layers.size()) ? scaled<double>(layers[layer_id + 1].height) : 0.;
        for (const auto &[k, list] : above)
            for (const Piece &p : list)
                for (const Interval &chord : at(area[layer_id], k)) {
                    double lo = std::max(chord.lo, p.lo + p.dir * shift), hi = std::min(chord.hi, p.hi + p.dir * shift);
                    if (hi <= lo)
                        // Arrived at the wall or on solid infill.
                        continue;
                    if (p.dir < 0)
                        lo = std::max(chord.lo, std::min(lo, hi - min_piece));
                    else
                        hi = std::min(chord.hi, std::max(hi, lo + min_piece));
                    // Where the other wall got a lot closer (less than half as far), the piece turns around.
                    const double turn = p.dir < 0 ? chord.lo + (chord.hi - chord.lo) * 2. / 3. : chord.lo + (chord.hi - chord.lo) / 3.;
                    if (lo < turn)
                        pieces[k].push_back({ lo, std::min(hi, turn), -1 });
                    if (hi > turn)
                        pieces[k].push_back({ std::max(lo, turn), hi, 1 });
                }
        for (const auto &[k, list] : load[layer_id])
            for (const Interval &l : list)
                for (const Interval &chord : at(area[layer_id], k)) {
                    const double lo = std::max(chord.lo, l.lo), hi = std::min(chord.hi, l.hi), middle = 0.5 * (chord.lo + chord.hi);
                    if (hi <= lo)
                        continue;
                    if (lo < middle)
                        pieces[k].push_back({ lo, std::min(hi, middle), -1 });
                    if (hi > middle)
                        pieces[k].push_back({ std::max(lo, middle), hi, 1 });
                }
        above.clear();
        for (auto &[k, list] : pieces) {
            // The steps of the gradual infill carry the lines above them.
            std::vector<Piece> &kept = above[k];
            for (const Piece &p : list)
                for (const Interval &chord : at(free[layer_id], k))
                    if (const double lo = std::max(chord.lo, p.lo), hi = std::min(chord.hi, p.hi); hi > lo)
                        kept.push_back({ lo, hi, p.dir });
            merge(kept);
            // Print both directions as one line, also over a last small gap in the middle of an arch.
            std::vector<Interval> lines;
            for (const Piece &p : kept)
                lines.push_back({ p.lo, p.hi });
            std::sort(lines.begin(), lines.end(), [](const Interval &l, const Interval &r) { return l.lo < r.lo; });
            size_t n = 0;
            for (size_t i = 1; i < lines.size(); ++ i)
                if (lines[i].lo <= lines[n].hi + 0.5 * min_length)
                    lines[n].hi = std::max(lines[n].hi, lines[i].hi);
                else
                    lines[++ n] = lines[i];
            if (! lines.empty())
                lines.resize(n + 1);
            for (const Interval &l : lines)
                if (l.hi - l.lo >= min_length) {
                    const double y = k * distance;
                    out[layer_id].emplace_back(Point(coord_t(std::lround(c * l.lo - s * y)), coord_t(std::lround(s * l.lo + c * y))),
                                               Point(coord_t(std::lround(c * l.hi - s * y)), coord_t(std::lround(s * l.hi + c * y))));
                }
        }
    }
    return out;
}

void FillArches::_fill_surface_single(
    const FillParams              &params,
    unsigned int                   /* thickness_layers */,
    const std::pair<float, Point> & /* direction */,
    ExPolygon                      expolygon,
    Polylines                     &polylines_out)
{
    // The expolygon is already shrunk by half a line width (Fill::fill_surface()): ends on its edge are the ones that connect_infill()
    // joins along the walls or anchors (shrunk once more, no line touched it, every piece was printed on its own).
    Polylines    fill_lines = intersection_pl(this->lines, expolygon);
    const double min_length = scaled<double>(2. * this->spacing);
    fill_lines.erase(std::remove_if(fill_lines.begin(), fill_lines.end(), [min_length](const Polyline &pl) { return pl.length() < min_length; }), fill_lines.end());
    if (params.dont_connect() || fill_lines.size() <= 1)
        append(polylines_out, chain_polylines(std::move(fill_lines)));
    else
        connect_infill(std::move(fill_lines), expolygon, polylines_out, this->spacing, params);
}

void PrintObject::prepare_arches_infill()
{
    for (size_t region_id = 0; region_id < this->num_printing_regions(); ++ region_id) {
        for (Layer *layer : m_layers)
            layer->get_region(int(region_id))->m_arches_infill.clear();
        const PrintRegion       &region = this->printing_region(region_id);
        const PrintRegionConfig &config = region.config();
        if (config.fill_pattern != ipArches || config.fill_density.value <= 0. || config.fill_density.value >= 100.)
            continue;
        const double spacing  = region.flow(*this, frInfill, m_config.layer_height, false).spacing();
        const double distance = spacing * 100. / config.fill_density.value;
        const bool   gradual  = ! gradual_infill_densities(config).empty();
        std::vector<ArchesLayer> layers(m_layers.size());
        tbb::parallel_for(tbb::blocked_range<size_t>(0, m_layers.size()), [&](const tbb::blocked_range<size_t> &range) {
            const auto steps = [](const LayerRegion &layerm) {
                Polygons out;
                for (const GradualInfillArea &area : layerm.gradual_infill())
                    polygons_append(out, to_polygons(area.expolygons));
                return out;
            };
            for (size_t layer_id = range.begin(); layer_id < range.end(); ++ layer_id) {
                m_print->throw_if_canceled();
                const Layer       &layer  = *m_layers[layer_id];
                const LayerRegion &layerm = *layer.get_region(int(region_id));
                ArchesLayer       &out    = layers[layer_id];
                out.height = layer.height;
                out.area   = union_(to_polygons(layerm.fill_surfaces().filter_by_types({ stInternal, stInternalVoid })));
                if (out.area.empty())
                    continue;
                const Polygons steps_here = steps(layerm);
                out.free = steps_here.empty() ? out.area : diff(out.area, steps_here);
                if (layer.upper_layer == nullptr)
                    continue;
                Polygons sparse_above, steps_above;
                for (const LayerRegion *above : layer.upper_layer->regions()) {
                    polygons_append(sparse_above, to_polygons(above->fill_surfaces().filter_by_types({ stInternal, stInternalVoid })));
                    polygons_append(steps_above, steps(*above));
                }
                // Without the line next to the walls, which they carry, slivers and tiny overhangs, see add_growing_tops().
                const float line = float(layerm.flow(frSolidInfill).scaled_spacing());
                for (const ExPolygon &solid : opening_ex(diff_ex(shrink(out.area, line), sparse_above), 0.25f * line))
                    if (solid.area() > 9. * line * line)
                        // The bridges of a top end on the next line.
                        polygons_append(out.load, expand(to_polygons(solid), gradual ? line : scaled<float>(distance)));
                // The lines of the lowest step of the gradual infill.
                if (! steps_above.empty())
                    polygons_append(out.load, opening(diff(union_(steps_above), steps_here), scaled<float>(0.5 * spacing)));
                out.load = intersection(union_(out.load), out.free);
            }
        });
        std::vector<Polylines> lines = arches_infill(layers, region_fill_angle(config, *this, false), scaled<double>(distance), scaled<double>(4. * spacing));
        for (size_t layer_id = 0; layer_id < m_layers.size(); ++ layer_id)
            m_layers[layer_id]->get_region(int(region_id))->m_arches_infill = std::move(lines[layer_id]);
    }
}

} // namespace Slic3r
