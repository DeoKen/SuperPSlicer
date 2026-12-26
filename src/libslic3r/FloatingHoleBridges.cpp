// Support floating holes by bridge layers (floating_hole_bridges): PrintObject::apply_floating_hole_bridges(),
// called by PrintObject::slice(). Doc: "Fork features.md", section 44.

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <utility>
#include <vector>

#include "OverhangsCut.hpp"
#include "libslic3r/Geometry.hpp"
#include "libslic3r/BoundingBox.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/ExPolygon.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/LayerRegion.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/Polygon.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/libslic3r.h"

namespace Slic3r {

namespace {

// Range of the projections of the points on the unit vector n.
std::pair<double, double> floating_hole_extent(const Polygon &polygon, const Vec2d &n)
{
    double lo = std::numeric_limits<double>::max(), hi = std::numeric_limits<double>::lowest();
    for (const Point &p : polygon.points) {
        const double t = p.cast<double>().dot(n);
        lo = std::min(lo, t);
        hi = std::max(hi, t);
    }
    return { lo, hi };
}

// The band of the plane between the two lines along `angle` that touch the hole on both sides, long enough to cross `reach`
// (a box around the void).
Polygon floating_hole_strip(const Polygon &hole, double angle, const BoundingBox &reach)
{
    const Vec2d  u(std::cos(angle), std::sin(angle));
    const Vec2d  n(-u.y(), u.x());
    const auto [lo, hi] = floating_hole_extent(hole, n);
    const Vec2d  c   = reach.center().cast<double>();
    const double len = reach.size().cast<double>().norm();
    const double mid = c.dot(u);
    Polygon strip(Points{ Point((u * (mid - len) + n * lo).cast<coord_t>()), Point((u * (mid + len) + n * lo).cast<coord_t>()),
                          Point((u * (mid + len) + n * hi).cast<coord_t>()), Point((u * (mid - len) + n * hi).cast<coord_t>()) });
    strip.make_counter_clockwise();
    return strip;
}

// Opening left in the void after the bridge layers 0..k: the void cut down to the strips along angle0 + i * PI / n.
Polygons floating_hole_opening(const Polygon &void_area, const Polygon &hole, double angle0, size_t n, size_t k)
{
    const BoundingBox reach = get_extents(void_area);
    Polygons opening{ void_area };
    for (size_t i = 0; i <= k && ! opening.empty(); ++ i)
        opening = intersection(opening, Polygons{ floating_hole_strip(hole, angle0 + double(i) * PI / double(n), reach) });
    return opening;
}

// Longest bridge line of the first layer at this angle: lines along it across the void beside the hole.
double floating_hole_longest_line(const Polygon &void_area, const Polygon &hole, double angle, coord_t spacing)
{
    const Polygons beside = diff(Polygons{ void_area }, Polygons{ floating_hole_strip(hole, angle, get_extents(void_area)) });
    if (beside.empty())
        return 0.;
    // The lines as the bridges lay them, from the hole's tangents outwards (from the bounding box, their places moved with
    // the angle and so did the length of the line next to the hole).
    const Vec2d u(std::cos(angle), std::sin(angle));
    const Vec2d n(-u.y(), u.x());
    const auto [lo, hi] = floating_hole_extent(hole, n);
    const auto [vlo, vhi] = floating_hole_extent(void_area, n);
    const auto [ulo, uhi] = floating_hole_extent(void_area, u);
    const auto line_at = [&](double t) {
        return Line(Point((u * (ulo - spacing) + n * t).cast<coord_t>()), Point((u * (uhi + spacing) + n * t).cast<coord_t>()));
    };
    Lines lines;
    for (double t = hi + 0.5 * spacing; t < vhi; t += spacing)
        lines.push_back(line_at(t));
    for (double t = lo - 0.5 * spacing; t > vlo; t -= spacing)
        lines.push_back(line_at(t));
    double longest = 0.;
    for (const Line &line : intersection_ln(lines, beside))
        longest = std::max(longest, line.length());
    return longest;
}

// Farthest a corner of the opening is from the hole.
double floating_hole_corner_gap(const Polygons &opening, const Polygon &hole)
{
    double gap = 0.;
    for (const Polygon &polygon : opening)
        for (const Point &p : polygon.points) {
            double best = std::numeric_limits<double>::max();
            for (size_t i = 0; i < hole.points.size(); ++ i) {
                const Vec2d a = hole.points[i].cast<double>(), b = hole.points[(i + 1) % hole.points.size()].cast<double>();
                const Vec2d v = b - a, w = p.cast<double>() - a;
                const double t = v.squaredNorm() > 0 ? std::clamp(w.dot(v) / v.squaredNorm(), 0., 1.) : 0.;
                best = std::min(best, (a + v * t - p.cast<double>()).norm());
            }
            gap = std::max(gap, best);
        }
    return gap;
}

// The layer still has this hole (same place, about the same size) and closes the void around it.
bool floating_hole_continues(const ExPolygons &slices, const Polygon &void_area, const Polygon &hole)
{
    const double hole_area = hole.area();
    bool found = false;
    for (const ExPolygon &island : slices)
        for (const Polygon &h : island.holes)
            if (std::abs(std::abs(h.area()) - hole_area) < 0.1 * hole_area &&
                (h.centroid() - hole.centroid()).cast<double>().norm() < scale_(0.1))
                found = true;
    if (! found)
        return false;
    Polygons material = to_polygons(slices);
    material.push_back(hole);
    return Slic3r::area(diff(Polygons{ void_area }, union_(material))) < 0.02 * void_area.area();
}

} // namespace

// A hole of a layer floating over a void of the layer below (material all around the void, the hole inside it with a gap
// all around), like a screw hole over a counterbore printed from below: with floating_hole_bridges, the layers over the void
// are cut to two parallel bridges each, tangent to the hole, turned by PI / N per layer, so that after N layers the opening is
// a regular 2N-gon around the hole (N chosen so that its corners are within half an external perimeter width of the hole).
// The bridge directions are kept in Layer::forced_bridges, the areas in Layer::floating_hole_zones (left alone by the
// overhangs cut). Without the option, floating holes wider than 2 mm give a warning. Runs after slice_volumes(), before
// the overhangs cut; sequential (a layer is checked against the layer below as already cut).
void PrintObject::apply_floating_hole_bridges(bool after_cut, FloatingHoleWarning &warning)
{
    if (! after_cut)
        for (Layer *layer : m_layers) {
            layer->forced_bridges.clear();
            layer->floating_hole_zones.clear();
        }
    for (size_t layer_id = 1; layer_id < m_layers.size(); ++ layer_id) {
        m_print->throw_if_canceled();
        Layer       *layer = m_layers[layer_id];
        const Layer *lower = m_layers[layer_id - 1];
        // Collect first, then cut: the cut changes the layers above, not this one's holes.
        struct Floating { Polygon void_area; Polygon hole; const LayerRegion *layerm; };
        std::vector<Floating> floating;
        for (const ExPolygon &island : layer->lslices)
            for (const Polygon &hole_cw : island.holes) {
                Polygon hole = hole_cw;
                hole.make_counter_clockwise();
                // Second pass: the holes found before the cut are done.
                if (after_cut && expolygons_contain(layer->floating_hole_zones, hole.points.front()))
                    continue;
                const BoundingBox hole_bbox = get_extents(hole);
                // The void of the layer below around it.
                const Polygon *void_found = nullptr;
                for (const ExPolygon &lower_island : lower->lslices)
                    if (get_extents(lower_island.contour).contains(hole_bbox))
                        for (const Polygon &v : lower_island.holes) {
                            const BoundingBox vb = get_extents(v);
                            if (vb.contains(hole_bbox.min) && vb.contains(hole_bbox.max) && v.contains(hole.points.front())) {
                                void_found = &v;
                                break;
                            }
                        }
                if (void_found == nullptr)
                    continue;
                Polygon void_area = *void_found;
                void_area.make_counter_clockwise();
                // The region of the ceiling over the void, for its options and line width.
                const LayerRegion *layerm = nullptr;
                double best = 0.;
                for (const LayerRegion *r : layer->regions()) {
                    const double a = Slic3r::area(intersection(to_polygons(r->slices().surfaces), Polygons{ void_area }));
                    if (a > best) {
                        best   = a;
                        layerm = r;
                    }
                }
                if (layerm == nullptr)
                    continue;
                const coord_t width = layerm->flow(frExternalPerimeter).scaled_width();
                // A gap all around the hole, nothing else in the void (one hole, no island in it or below it), and the
                // ceiling closed around the hole.
                if (! diff(Polygons{ hole }, offset(void_area, -float(width))).empty())
                    continue;
                size_t holes_in_void = 0;
                bool   other = false;
                for (const ExPolygon &i : layer->lslices) {
                    if (hole.contains(i.contour.points.front()))
                        other = true;
                    for (const Polygon &h : i.holes)
                        if (void_area.contains(h.points.front()))
                            ++ holes_in_void;
                }
                for (const ExPolygon &i : lower->lslices)
                    if (void_area.contains(i.contour.points.front()))
                        other = true;
                // The hole goes on up unchanged (a countersink printed from below narrows on every layer: a slope).
                if (other || holes_in_void != 1 || ! floating_hole_continues(layer->lslices, void_area, hole) ||
                    layer_id + 1 >= m_layers.size() || ! floating_hole_continues(m_layers[layer_id + 1]->lslices, void_area, hole))
                    continue;
                floating.push_back({ std::move(void_area), std::move(hole), layerm });
            }

        for (const Floating &f : floating) {
            const PrintRegionConfig &config = f.layerm->region().config();
            if (! config.floating_hole_bridges.value) {
                // The overhangs cut leaves the ceiling as the model has it (PrusaSlicer's bridge over the void): bridges
                // under floating holes are this option's job (user, 2026-10-30).
                append(layer->floating_hole_zones, ExPolygons{ ExPolygon(f.void_area) });
                // Width of the hole: largest of its widths over the directions.
                double w = 0.;
                for (int deg = 0; deg < 180; deg += 5) {
                    const double a = Geometry::deg2rad(double(deg));
                    const auto [lo, hi] = floating_hole_extent(f.hole, Vec2d(-std::sin(a), std::cos(a)));
                    w = std::max(w, unscale<double>(hi - lo));
                }
                if (w > 2.) {
                    ++ warning.count;
                    if (w > warning.width) {
                        warning.width = w;
                        warning.z     = layer->print_z;
                    }
                }
                continue;
            }
            const coord_t spacing = f.layerm->bridging_flow(frSolidInfill).scaled_spacing();
            // Number of layers per direction of the first one: the polygon's corners within half an external perimeter width
            // of the hole. The fewest layers first (a hexagon hole: 3 along its sides; across its corners the polygon never
            // fits it), then the closest fit (the sides exactly, not a few degrees off), then the shortest bridges among
            // those directions; X when that is as short (a round void).
            const double max_gap = 0.5 * double(f.layerm->flow(frExternalPerimeter).scaled_width());
            std::vector<size_t> needed(180);
            std::vector<double> gap(180);
            for (int deg = 0; deg < 180; ++ deg) {
                const double angle = Geometry::deg2rad(double(deg));
                size_t k = 2;
                for (;; ++ k) {
                    gap[deg] = floating_hole_corner_gap(floating_hole_opening(f.void_area, f.hole, angle, k, k - 1), f.hole);
                    if (gap[deg] <= max_gap || k == 16)
                        break;
                }
                needed[deg] = k;
            }
            const size_t n = *std::min_element(needed.begin(), needed.end());
            double best_gap = std::numeric_limits<double>::max();
            for (int deg = 0; deg < 180; ++ deg)
                if (needed[deg] == n)
                    best_gap = std::min(best_gap, gap[deg]);
            std::vector<double> longest(180, std::numeric_limits<double>::max());
            for (int deg = 0; deg < 180; ++ deg)
                if (needed[deg] == n && gap[deg] <= best_gap + scale_(0.02))
                    longest[deg] = floating_hole_longest_line(f.void_area, f.hole, Geometry::deg2rad(double(deg)), spacing);
            const auto   shortest = std::min_element(longest.begin(), longest.end());
            const int    best_deg = longest.front() <= *shortest * 1.005 + scale_(0.01) ? 0 : int(shortest - longest.begin());
            const double angle0   = Geometry::deg2rad(double(best_deg));
            Polygons prev{ f.void_area };
            size_t   k = 0;
            for (; k < n && layer_id + k < m_layers.size(); ++ k) {
                Layer *l = m_layers[layer_id + k];
                if (k > 0 && ! floating_hole_continues(l->lslices, f.void_area, f.hole))
                    break;
                const Polygons opening = floating_hole_opening(f.void_area, f.hole, angle0, n, k);
                for (LayerRegion *layerm : l->m_regions) {
                    if (layerm->slices().empty())
                        continue;
                    ExPolygons cut = diff_ex(to_expolygons(layerm->slices().surfaces), opening);
                    overhangs_cut_canonical(cut);
                    layerm->m_slices.set(std::move(cut), stInternal);
                }
                l->make_slices();
                double angle = std::fmod(angle0 + double(k) * PI / double(n), PI);
                l->forced_bridges.push_back({ diff_ex(prev, opening), angle < 0 ? angle + PI : angle });
                append(l->floating_hole_zones, ExPolygons{ ExPolygon(f.void_area) });
                prev = opening;
            }
            // The hole printed on the polygon: its corners left as they are.
            if (layer_id + k < m_layers.size())
                append(m_layers[layer_id + k]->floating_hole_zones, ExPolygons{ ExPolygon(f.void_area) });
        }
    }
}

} // namespace Slic3r
