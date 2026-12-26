// Overhangs cut (SuperSlicer overhangs_max_slope, overhangs_bridge_threshold): PrintObject::apply_overhangs_cut(),
// called by PrintObject::slice(). Doc: "Fork features.md", section 43.

#include "OverhangsCut.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <utility>
#include <vector>

#include "libslic3r/BridgeDetector.hpp"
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

// Counter-clockwise angle from vector a to vector b, in (-PI, PI].
double overhangs_cut_angle_ccw(const Point &a, const Point &b)
{
    const double ax = double(a.x()), ay = double(a.y()), bx = double(b.x()), by = double(b.y());
    return std::atan2(ax * by - ay * bx, ax * bx + ay * by);
}

Point overhangs_cut_point_at(const Point &from, const Point &to, double distance)
{
    const Vec2d  v   = (to - from).cast<double>();
    const double len = v.norm();
    return len <= 0. ? from : Point(from + (v * (distance / len)).cast<coord_t>());
}

// Removes zig-zags left by the cut (ported from SuperSlicer smoothen()): very short segments are merged into their middle,
// short segments between a convex and a concave corner (less sharp than threshold) are flattened.
void overhangs_cut_smoothen(Polygon &poly, double max_length, double threshold)
{
    Points &pts = poly.points;
    const auto prev_idx = [&pts](size_t i, size_t back) { return (i + pts.size() - back) % pts.size(); };
    double min_d2 = (max_length / 20) * (max_length / 20);
    for (size_t i = 0; i < pts.size() && pts.size() > 3; ++ i) {
        const size_t im1 = prev_idx(i, 1);
        if ((pts[i] - pts[im1]).cast<double>().squaredNorm() < min_d2) {
            pts[im1] = Line(pts[im1], pts[i]).midpoint();
            pts.erase(pts.begin() + i);
            -- i;
        }
    }
    const double max_d2 = max_length * max_length;
    min_d2 = (max_length / 5) * (max_length / 5);
    bool   previous_culled   = false;
    double prev_angle_culled = 0;
    for (size_t i = 0; i < pts.size(); ++ i) {
        if (pts.size() <= 3)
            return;
        bool next_culled = false;
        const size_t im1 = prev_idx(i, 1), im2 = prev_idx(i, 2), ip1 = (i + 1) % pts.size();
        const double my_d2 = (pts[i] - pts[im1]).cast<double>().squaredNorm();
        if (my_d2 < max_d2) {
            const bool   too_short  = my_d2 < min_d2;
            const double prev_angle = previous_culled ? prev_angle_culled : overhangs_cut_angle_ccw(pts[im2] - pts[im1], pts[i] - pts[im1]);
            const double next_angle = overhangs_cut_angle_ccw(pts[im1] - pts[i], pts[ip1] - pts[i]);
            if ((prev_angle < 0 && next_angle > 0) || (prev_angle > 0 && next_angle < 0)) {
                if (too_short || (std::abs(prev_angle) < threshold && std::abs(next_angle) < threshold)) {
                    const Point mid = Line(pts[im1], pts[i]).midpoint();
                    if ((pts[im2] - pts[im1]).cast<double>().squaredNorm() > max_d2) {
                        pts[im1] = overhangs_cut_point_at(pts[im1], pts[im2], max_length);
                        if ((pts[i] - pts[ip1]).cast<double>().squaredNorm() > max_d2)
                            pts[i] = overhangs_cut_point_at(pts[i], pts[ip1], max_length);
                        else
                            pts[i] = mid;
                    } else {
                        pts[im1] = mid;
                        if ((pts[i] - pts[ip1]).cast<double>().squaredNorm() > max_d2) {
                            pts[i] = overhangs_cut_point_at(pts[i], pts[ip1], max_length);
                        } else {
                            pts.erase(pts.begin() + i);
                            -- i;
                        }
                    }
                    next_culled       = true;
                    prev_angle_culled = next_angle;
                }
            }
        }
        previous_culled = next_culled;
    }
}

// The part of an unsupported area that can be bridged: lines at the bridge angle found by the BridgeDetector, spaced by the
// bridge line spacing, anchored on the lower slices at both ends (two separate anchor pieces) and, if max_length > 0, not
// longer than max_length over the unsupported area. Like SuperSlicer's BridgeDetector::coverage(), but PrusaSlicer's own
// detector (used for the bridges) is left unchanged. SuperSlicer's max length test is never reached (good_line is still
// false there); this one is applied.
// A hole of the area that stays empty in the layer above (`upper`, nullptr = nothing above), like the screw hole through
// the ceiling of a counterbore, is bridged over: the lines may cross it (as the bridge infill does). Without that the
// lines next to it end in the hole, aren't anchored at both ends, and the ceiling was cut into layers of blobs. An area
// around a hole that closes in the layer above (a step of a dome around its opening) is a slope, not a bridge: no coverage
// (straight lines across the ring between its supported edges left bumps in the cut).
// True if a hole of the area doesn't stay empty in the layer above (`upper`, nullptr = nothing above): the area is a ring
// around an opening that closes further up (a step of a dome), a slope, not a bridge.
bool overhangs_cut_around_closing_hole(const ExPolygon &area, const ExPolygons *upper, coord_t spacing)
{
    if (upper == nullptr)
        return false;
    for (const Polygon &hole : area.holes) {
        Polygon inside = hole;
        inside.make_counter_clockwise();
        // Any material of the layer above inside the hole (a few microns in, against rounding): a dome closes by only the
        // slope per layer, a straight screw hole has the same outline on every layer.
        const Polygons shrunk = offset(inside, -float(scale_(0.02)));
        if (shrunk.empty() || Slic3r::area(intersection(shrunk, to_polygons(*upper))) > scale_(0.1) * scale_(0.1))
            return true;
    }
    return false;
}

ExPolygons overhangs_cut_bridge_coverage(const ExPolygon &area, const ExPolygons &lower, const ExPolygons &material, const ExPolygons *upper, coord_t spacing, double max_length)
{
    if (overhangs_cut_around_closing_hole(area, upper, spacing))
        return {};
    const ExPolygon &span = area;
    BridgeDetector detector(span, lower, spacing);
    if (! detector.detect_angle())
        return {};
    const double     angle   = detector.angle;
    const Polygons   grown   = offset(span, float(spacing));
    const ExPolygons anchors = intersection_ex(grown, lower);
    if (anchors.empty())
        return {};
    const Polygons anchor_polys = to_polygons(anchors);
    const Polygons area_polys   = to_polygons(span);
    Lines lines;
    {
        const BoundingBox bbox = get_extents_rotated(grown, -angle);
        const double s = std::sin(angle), c = std::cos(angle);
        for (coord_t y = bbox.min.y() + spacing / 2; y <= bbox.max.y(); y += spacing)
            lines.emplace_back(Point(coord_t(std::round(c * bbox.min.x() - s * y)), coord_t(std::round(c * y + s * bbox.min.x()))),
                               Point(coord_t(std::round(c * bbox.max.x() - s * y)), coord_t(std::round(c * y + s * bbox.max.x()))));
    }
    Polygons     covered;
    const double half = 0.5 * spacing + SCALED_EPSILON;
    // Clipped half as far out as the anchors reach, so that the ends of the lines are inside the anchors, not on their edge,
    // and to the material of the layer shrunk by as much: a line passing over (or grazing) empty space of the layer, like a
    // screw hole, is cut there and not anchored, so the edge of the bridged part next to it is one straight line. (Growing
    // only the holes of the area missed a screw hole that splits the area in two, and the lines next to it kinked the edge.)
    const Polygons clip = intersection(offset(span, 0.5f * float(spacing)), offset(material, -0.5f * float(spacing)));
    for (const Line &line : intersection_ln(lines, clip)) {
        if (! expolygons_contain(anchors, line.a) || ! expolygons_contain(anchors, line.b))
            continue;
        // Anchored on two separate pieces, i.e. it crosses the unsupported area.
        if (intersection_ln(Lines{ line }, anchor_polys).size() < 2)
            continue;
        // And it reaches away from the support: a line across the inside of a curve touches the same curved wall at both
        // ends and stays close to it (its middle at most the sagitta away, a small part of its length); a bridge across
        // a gap has its middle half the gap away (user, 2026-11-15: such chords on a slot were kept as bridges in random
        // pieces).
        {
            const Lines over = intersection_ln(Lines{ line }, area_polys);
            const Line *longest = nullptr;
            for (const Line &l : over)
                if (longest == nullptr || l.length() > longest->length())
                    longest = &l;
            if (longest != nullptr) {
                const Point mid = longest->midpoint();
                double dist = std::numeric_limits<double>::max();
                for (const Polygon &anchor : anchor_polys)
                    for (const Line &edge : anchor.lines())
                        dist = std::min(dist, edge.distance_to(mid));
                if (dist < 0.25 * longest->length())
                    continue;
            }
        }
        if (max_length > 0) {
            double over = 0;
            for (const Line &l : intersection_ln(Lines{ line }, area_polys))
                over += l.length();
            if (over > max_length)
                continue;
        }
        const Vec2d d = (line.b - line.a).cast<double>().normalized() * half;
        const Vec2d n(-d.y(), d.x());
        const Vec2d a = line.a.cast<double>(), b = line.b.cast<double>();
        Polygon rect(Points{ Point((a - n).cast<coord_t>()), Point((b - n).cast<coord_t>()), Point((b + n).cast<coord_t>()), Point((a + n).cast<coord_t>()) });
        rect.make_counter_clockwise();
        covered.emplace_back(std::move(rect));
    }
    if (covered.empty())
        return {};
    covered = union_(covered);
    // Up to the tangents of the holes of the layer along the lines: where the lines fall left up to a line width between
    // the last line and the hole, so the hole printed on the bridges (a screw hole on the square of a counterbore ceiling)
    // had its perimeter over the edge of the bridged area or past it, randomly overhang. Straight, across the area (grown
    // along the hole's outline, the edges of the bridges got bumps).
    const BoundingBox bbox = get_extents(grown);
    const BoundingBox rotated_bbox = get_extents_rotated(grown, -angle);
    Polygons slabs;
    for (const ExPolygon &island : material)
        if (island.contour.bounding_box().overlap(bbox))
            for (const Polygon &hole : island.holes)
                if (hole.bounding_box().overlap(bbox)) {
                    const BoundingBox hb = get_extents_rotated(hole, -angle);
                    for (const coord_t y : { hb.max.y(), hb.min.y() - spacing }) {
                        Polygon slab(Points{ Point(rotated_bbox.min.x(), y), Point(rotated_bbox.max.x(), y),
                                             Point(rotated_bbox.max.x(), y + spacing), Point(rotated_bbox.min.x(), y + spacing) });
                        slab.rotate(angle);
                        slabs.emplace_back(std::move(slab));
                    }
                }
    if (! slabs.empty())
        covered = union_(covered, intersection(offset(covered, float(spacing)), slabs));
    return intersection_ex(covered, ExPolygons{ area });
}

// Flat faces of the model (user, 2026-11-15): where the model's own outline jumps out in one layer after a wall that didn't
// move, the model has a horizontal face there (a groove ceiling, a ledge, a tunnel ceiling, a mushroom top): nothing to
// make steeper, it is left as sliced. Decided on the model's slices only (this layer, the one below and the one under it),
// per piece of the model's overhang:
// - pieces not wider than twice the slope are left to the cut (the first step of a curve, a little past the slope);
// - a ring around a hole that closes in the layer above is a step of a dome, a slope;
// - the step of the layer below next to the piece (its area there per length of the piece's edge on the layer below) is
//   compared to the piece's own step (area per that length): flat if the layer below moved by less than the slope, or by
//   less than a third of this step (a slope ending in a flat ceiling: the ceiling is flat);
// - a piece touching nothing below is left as sliced as well (cutting it would remove it).
// A flat piece is kept with the material next to it that the cut removed below (cut back slope under the ceiling), within
// twice the piece's step: else the ceiling would float off the cut slope.
ExPolygons overhangs_cut_flat_faces(const ExPolygons &uncut, const ExPolygons &lower_uncut, const ExPolygons &lower2_uncut,
    const ExPolygons &lower_cut, const ExPolygons *upper, coord_t enlargement, coord_t spacing)
{
    ExPolygons out;
    const ExPolygons overhang = diff_ex(uncut, lower_uncut, ApplySafetyOffset::Yes);
    if (overhang.empty())
        return out;
    const Polygons   step_below  = diff(lower_uncut, lower2_uncut, ApplySafetyOffset::Yes);
    const Polygons   lower_grown = offset(lower_uncut, float(scale_(0.01)));
    const ExPolygons lag         = diff_ex(intersection(uncut, lower_uncut), lower_cut, ApplySafetyOffset::Yes);
    for (const ExPolygon &piece : overhang) {
        if (offset_ex(piece, - float(enlargement)).empty())
            continue;
        {
            // Only the holes empty in this layer (a dome's opening; a ring around a column has the column in its hole).
            ExPolygon open_holes(piece.contour);
            for (const Polygon &hole : piece.holes) {
                Polygon inside = hole;
                inside.make_counter_clockwise();
                const Polygons shrunk = offset(inside, -float(scale_(0.02)));
                if (! shrunk.empty() && Slic3r::area(intersection(shrunk, to_polygons(uncut))) < 0.5 * Slic3r::area(shrunk))
                    open_holes.holes.push_back(hole);
            }
            if (overhangs_cut_around_closing_hole(open_holes, upper, spacing))
                continue;
        }
        double attached = 0;
        for (const Polyline &pl : intersection_pl(to_polylines(piece), lower_grown))
            attached += pl.length();
        const double step = attached > 0 ? piece.area() / attached : std::numeric_limits<double>::max();
        if (attached > 0) {
            const double reach      = std::min(step, double(scale_(10.)));
            const double step_lower = Slic3r::area(intersection(offset(piece, float(std::max(reach, double(spacing)))), step_below)) / attached;
            if (step_lower >= std::max(double(enlargement), step / 3.))
                continue;
        }
        out.push_back(piece);
        const Polygons near_piece = offset(piece, float(scale_(0.01)));
        const Polygons reach      = offset(piece, float(std::max(2. * std::min(step, double(scale_(10.))), double(spacing))));
        for (const ExPolygon &l : lag)
            if (! intersection(to_polygons(l), near_piece).empty())
                append(out, intersection_ex(ExPolygons{ l }, reach));
    }
    return union_ex(out);
}

// Where the cut may act (user, 2026-11-16: "overhangs max slope should only apply to holes"; a 45 degree chamfer under a box
// hanging off a wall was cut, it is a regular overhang). Decided on the model's own slices (`model`, all layers as sliced),
// per layer the area (a little grown) where the layer may be cut:
// - horizontal holes and arch tunnels, which close from both sides: an overhang of the model (past the slope) whose front, the
//   empty space it grows into, is a gap of the layer narrower than 2 r (filled by a closing of radius r, r 1..32 mm) that the model closes over
//   within 2 r + 1 mm of height (the gap at least 95 % material in one of the layers above): the gap and the overhang;
// - domes: an enclosed hole of the layer below that the layer narrows all around (3/4 of its edge or more) and that
//   narrows faster and faster up its run of narrowing layers (largest step at least 1.5 x the median; the last step of a
//   run of 3 or more, which only reaches the hole above, left out): the hole. A countersink (constant step, a cone) and a
//   counterbore (one step) are not domes.
// Everything else (chamfers, ledges, flared columns, fillets, slots that stay open) is printed as sliced.
std::vector<ExPolygons> overhangs_cut_hole_zones(const std::vector<ExPolygons> &model, const std::vector<double> &print_z,
    coord_t enlargement, coord_t nozzle, const std::function<void()> &throw_if_canceled)
{
    const size_t n = model.size();
    std::vector<ExPolygons> zones(n);
    if (n < 2)
        return zones;
    const double tiny_area = scale_(0.1) * scale_(0.1);

    // Domes. Holes of every layer (counterclockwise), the hole of the next layer each one narrows into (largest overlap,
    // -1: closed), the step and whether the narrowing goes all around.
    struct Hole { Polygon poly; double area; double perimeter; BoundingBox bbox; int next = -1; double step = 0; bool narrowing = false; };
    std::vector<std::vector<Hole>> holes(n);
    for (size_t i = 0; i < n; ++ i)
        for (const ExPolygon &island : model[i])
            for (const Polygon &h : island.holes) {
                Hole hole;
                hole.poly = h;
                hole.poly.make_counter_clockwise();
                hole.area      = hole.poly.area();
                hole.perimeter = hole.poly.length();
                hole.bbox      = get_extents(hole.poly);
                if (hole.area > tiny_area && hole.perimeter > 0)
                    holes[i].emplace_back(std::move(hole));
            }
    for (size_t i = 0; i + 1 < n; ++ i) {
        throw_if_canceled();
        const Polygons upper_shrunk = offset(model[i + 1], - float(scale_(0.01)));
        for (Hole &hole : holes[i]) {
            double best = 0;
            for (size_t k = 0; k < holes[i + 1].size(); ++ k) {
                const Hole &up = holes[i + 1][k];
                if (! up.bbox.overlap(hole.bbox))
                    continue;
                const double overlap = Slic3r::area(intersection(Polygons{ hole.poly }, Polygons{ up.poly }));
                if (overlap > best) {
                    best      = overlap;
                    hole.next = int(k);
                }
            }
            const double next_area = hole.next < 0 ? 0. : holes[i + 1][hole.next].area;
            hole.step = (hole.area - next_area) / hole.perimeter;
            if (hole.step > scale_(0.01)) {
                double covered = 0;
                for (const Polyline &pl : intersection_pl(Polylines{ to_polyline(hole.poly) }, upper_shrunk))
                    covered += pl.length();
                hole.narrowing = covered >= 0.75 * hole.perimeter;
            }
        }
    }
    {
        // Runs of narrowing layers, followed from their first layer.
        std::vector<std::vector<bool>> reached(n);
        for (size_t i = 0; i < n; ++ i)
            reached[i].assign(holes[i].size(), false);
        for (size_t i = 0; i + 1 < n; ++ i)
            for (size_t k = 0; k < holes[i].size(); ++ k) {
                if (reached[i][k] || ! holes[i][k].narrowing)
                    continue;
                std::vector<std::pair<size_t, size_t>> run;
                for (size_t li = i, lk = k; li + 1 < n && holes[li][lk].narrowing; ) {
                    reached[li][lk] = true;
                    run.emplace_back(li, lk);
                    if (holes[li][lk].next < 0)
                        break;
                    lk = size_t(holes[li][lk].next);
                    ++ li;
                }
                std::vector<double> steps;
                for (size_t r = 0; r < run.size(); ++ r)
                    if (r + 1 < run.size() || run.size() < 3)
                        steps.push_back(holes[run[r].first][run[r].second].step);
                if (steps.size() < 2)
                    continue;
                std::vector<double> sorted = steps;
                std::sort(sorted.begin(), sorted.end());
                const double median = sorted.size() % 2 ? sorted[sorted.size() / 2] : 0.5 * (sorted[sorted.size() / 2 - 1] + sorted[sorted.size() / 2]);
                if (sorted.back() < 1.5 * median)
                    continue;
                for (const auto &[li, lk] : run)
                    append(zones[li + 1], offset_ex(ExPolygon(holes[li][lk].poly), float(nozzle)));
            }
    }

    // Horizontal holes and arches. From points along the front edge of the overhang (every mm), straight out across the
    // empty space to the material on the other side (at most 64 mm): the model must close over the middle of that line
    // within its length + 1 mm of height (a round or 45 degree arch closes within half its width). Half of the front's
    // length or more: a hole; the overhang and the lines across the gap are the zone. (A closing of the layer's outline
    // leaked out of the open ends of a tunnel and never closed: the lower half of arches wasn't cut.)
    const coord_t max_gap = scaled<coord_t>(64.);
    for (size_t i = 1; i < n; ++ i) {
        throw_if_canceled();
        const Polygons   lower_grown = offset(model[i - 1], float(enlargement + scale_(0.01)));
        const ExPolygons pieces      = diff_ex(model[i], offset(model[i - 1], float(enlargement)));
        const Polygons   material    = to_polygons(model[i]);
        const Polygons   lower_material = to_polygons(model[i - 1]);
        for (const ExPolygon &piece : pieces) {
            if (piece.area() < tiny_area)
                continue;
            double  front_length = 0, closing_length = 0;
            // Directions of the closing fronts, sum of step * n n^T (see the slanted hole test below).
            double  nxx = 0, nxy = 0, nyy = 0;
            Polygons across;
            Polygon contour = piece.contour;
            contour.make_counter_clockwise();
            for (const Line &edge : contour.lines()) {
                const double length = edge.length();
                if (length < SCALED_EPSILON)
                    continue;
                const Vec2d d = (edge.b - edge.a).cast<double>() / length;
                // Outward normal of a counterclockwise contour.
                const Vec2d normal(d.y(), - d.x());
                const int samples = std::max(1, int(length / scale_(1.)));
                for (int s = 0; s < samples; ++ s) {
                    const Vec2d p = edge.a.cast<double>() + d * (length * (s + 0.5) / samples);
                    // Front edges only: away from the layer below.
                    if (contains(lower_grown, Point(p.cast<coord_t>()), true))
                        continue;
                    const double step = length / samples;
                    front_length += step;
                    const Point from((p + normal * double(scale_(0.05))).cast<coord_t>());
                    const Point to((p + normal * double(max_gap)).cast<coord_t>());
                    double hit = -1;
                    for (const Line &l : intersection_ln(Lines{ Line(from, to) }, material)) {
                        const double t = std::min((l.a - from).cast<double>().norm(), (l.b - from).cast<double>().norm());
                        if (hit < 0 || t < hit)
                            hit = t;
                    }
                    if (hit <= 0)
                        continue;
                    // The other side has to come closer as well, by a quarter of the slope or more: an arm that leans towards a wall
                    // closes over the gap by itself, that is a regular overhang (it was cut back to a stump).
                    if (contains(lower_material, Point((from.cast<double>() + normal * (hit + 0.25 * double(enlargement))).cast<coord_t>()), true))
                        continue;
                    const Point  middle((from.cast<double>() + normal * (0.5 * hit)).cast<coord_t>());
                    const double width_mm = unscale<double>(hit);
                    bool closes = false;
                    for (size_t j = i + 1; j < n && print_z[j] - print_z[i] <= width_mm + 1. + EPSILON; ++ j)
                        if (expolygons_contain(model[j], middle)) {
                            closes = true;
                            break;
                        }
                    if (closes) {
                        closing_length += step;
                        nxx += step * normal.x() * normal.x();
                        nxy += step * normal.x() * normal.y();
                        nyy += step * normal.y() * normal.y();
                        const Point end((from.cast<double>() + normal * hit).cast<coord_t>());
                        const Vec2d  side = d * (0.5 * step + double(nozzle));
                        Polygon band(Points{ Point((p - side).cast<coord_t>()), Point((p + side).cast<coord_t>()),
                                             Point((end.cast<double>() + side).cast<coord_t>()), Point((end.cast<double>() - side).cast<coord_t>()) });
                        band.make_counter_clockwise();
                        across.emplace_back(std::move(band));
                    }
                }
            }
            // At least 1 mm of it: raised lettering 0.4 mm off a wall has tiny arches inside its letters (user, 2026-11-16:
            // leave those alone).
            // Only holes close to horizontal (user, 2026-11-21, ExitModule_+Y: a 6 mm hole rising at about 25 degrees was cut
            // into ragged ends, slivers and a pocket closed by a bridge; "leave slanted holes alone"). The fronts of a
            // horizontal hole or an arch all face across it (their normals along one line, both ways); the top end of a
            // slanted hole's section (an ellipse moving along the hole every layer) is a front fanning around the end. Spread
            // of the normals = smaller / larger eigenvalue of the sum of n n^T: 0 for a horizontal hole, 0.1 for a 6 mm hole
            // rising at about 8 degrees (0.16 at 10, 0.5 at 20, 0.8 at 25); past about 55 degrees nothing sticks out past the
            // slope.
            bool slanted = false;
            if (closing_length > 0) {
                const double trace = nxx + nyy;
                const double root  = std::sqrt(std::max(0., 0.25 * (nxx - nyy) * (nxx - nyy) + nxy * nxy));
                const double large = 0.5 * trace + root, small = 0.5 * trace - root;
                slanted = large > 0 && small > 0.1 * large;
            }
            if (! slanted && front_length > 0 && closing_length >= 0.5 * front_length && closing_length >= scale_(1.)) {
                append(zones[i], offset_ex(piece, float(nozzle)));
                append(zones[i], union_ex(across));
            }
        }
    }
    for (ExPolygons &zone : zones)
        if (! zone.empty())
            zone = union_ex(zone);
    return zones;
}

} // namespace

// The same outlines in the same order with the same first points whatever the order of the input: the layers come out of
// the parallel slicing in an order that changes from run to run, the clipper results of the cut followed it, and the
// G-code changed between two exports of the same plate (the stock slices don't go through clipper here).
void overhangs_cut_canonical(ExPolygons &expolygons)
{
    const auto less = [](const Point &a, const Point &b) { return a.x() < b.x() || (a.x() == b.x() && a.y() < b.y()); };
    const auto start_at_min = [&less](Polygon &polygon) {
        if (! polygon.points.empty())
            std::rotate(polygon.points.begin(), std::min_element(polygon.points.begin(), polygon.points.end(), less), polygon.points.end());
    };
    for (ExPolygon &expolygon : expolygons) {
        start_at_min(expolygon.contour);
        for (Polygon &hole : expolygon.holes)
            start_at_min(hole);
        std::sort(expolygon.holes.begin(), expolygon.holes.end(),
            [&less](const Polygon &a, const Polygon &b) { return ! b.points.empty() && (a.points.empty() || less(a.points.front(), b.points.front())); });
    }
    std::sort(expolygons.begin(), expolygons.end(), [&less](const ExPolygon &a, const ExPolygon &b) {
        return ! b.contour.points.empty() && (a.contour.points.empty() || less(a.contour.points.front(), b.contour.points.front()));
    });
}

// Ported from SuperSlicer PrintObject::_max_overhang_threshold() (2.7.63): cuts the region slices, layer by layer from the
// bottom, so that no layer sticks out past the layer below by more than overhangs_max_slope, except over areas that can be
// bridged (overhangs_bridge_threshold). SuperSlicer's overhangs_bridge_upper_layers (leave empty what a bridge of the next
// layers will cover) was ported and removed on 2026-10-30: it only made those bridges a little longer.
// Runs after slice_volumes() (after the XY and hole compensations), before the slices are backed up; sequential, each layer
// uses the cut layer below.
bool PrintObject::apply_overhangs_cut()
{
    coord_t max_nozzle = 0;
    for (unsigned int extruder : this->object_extruders())
        max_nozzle = std::max(max_nozzle, coord_t(scale_(m_print->config().nozzle_diameter.get_at(extruder))));
    if (max_nozzle == 0)
        max_nozzle = coord_t(scale_(0.4));
    const auto enlargement_of = [max_nozzle](const PrintRegion &region) {
        return coord_t(scale_(region.config().overhangs_max_slope.get_abs_value(unscale<double>(max_nozzle))));
    };
    // Round joins: the cut outline of a layer is the one below grown, layer after layer; with mitered joins a round hole
    // turned into a lumpy polygon after a few layers at a small slope.
    const double round_tolerance = scale_(0.005);
    bool enabled = false;
    for (size_t region_id = 0; region_id < this->num_printing_regions(); ++ region_id)
        enabled |= enlargement_of(this->printing_region(region_id)) > 0;
    // An object that sliced to nothing has no layers: slice_volumes() deleted its empty layers, and front() of the emptied vector
    // read a deleted layer (crash slicing the adaptive PA calibration, 2026-11-05: an object of the walls before they were built).
    if (! enabled || m_layers.empty())
        return false;

    // Where the cut may act: holes only (overhangs_cut_hole_zones()), from the model's own slices.
    std::vector<ExPolygons> hole_zones;
    {
        coord_t max_enlargement = 0;
        for (size_t region_id = 0; region_id < this->num_printing_regions(); ++ region_id)
            max_enlargement = std::max(max_enlargement, enlargement_of(this->printing_region(region_id)));
        std::vector<ExPolygons> model;
        std::vector<double>     print_z;
        model.reserve(m_layers.size());
        print_z.reserve(m_layers.size());
        for (const Layer *layer : m_layers) {
            model.push_back(layer->lslices);
            print_z.push_back(layer->print_z);
        }
        hole_zones = overhangs_cut_hole_zones(model, print_z, max_enlargement, max_nozzle, [this]() { m_print->throw_if_canceled(); });
    }

    // The layer below as sliced, before its cut, and the one under it (for the first layer: the same, no step).
    ExPolygons lower_uncut  = m_layers.front()->lslices;
    ExPolygons lower2_uncut = lower_uncut;
    for (size_t layer_id = 1; layer_id < m_layers.size(); ++ layer_id) {
        m_print->throw_if_canceled();
        Layer       *layer       = m_layers[layer_id];
        const Layer *lower_layer = m_layers[layer_id - 1];
        bool modified = false;
        ExPolygons uncut = layer->lslices;
        // Where the cut removed material of the layer below.
        const Polygons lower_cut_away = diff(lower_uncut, lower_layer->lslices);
        // The holes of this layer, and where the cut is still behind the model below (it catches up by the slope).
        Polygons zone = to_polygons(hole_zones[layer_id]);
        if (! lower_cut_away.empty()) {
            // Without the slivers of rounding where the layer below was left as sliced; with the whole unsupported pieces
            // of this layer touching it (the top of a hole the cut hasn't closed yet: its middle too).
            const Polygons owed = offset(opening(lower_cut_away, float(scale_(0.02))), float(2 * max_nozzle));
            if (! owed.empty()) {
                Polygons grown = owed;
                for (const ExPolygon &piece : diff_ex(uncut, lower_layer->lslices, ApplySafetyOffset::Yes))
                    if (! intersection(to_polygons(piece), owed).empty())
                        append(grown, offset(piece, float(max_nozzle)));
                zone = union_(zone, grown);
            }
        }
        if (zone.empty()) {
            lower2_uncut = std::move(lower_uncut);
            lower_uncut  = std::move(uncut);
            continue;
        }
        const ExPolygons supported_area = intersection_ex(layer->lslices, lower_layer->lslices);
        for (LayerRegion *layerm : layer->m_regions) {
            const PrintRegionConfig &config      = layerm->region().config();
            const coord_t            enlargement = enlargement_of(layerm->region());
            if (enlargement <= 0 || layerm->slices().empty())
                continue;
            const coord_t    spacing       = layerm->bridging_flow(frSolidInfill).scaled_spacing();
            const double     max_bridge    = config.overhangs_bridge_threshold.value > 0 ? scale_(config.overhangs_bridge_threshold.value) : 0.;
            const bool       bridges       = config.overhangs_bridge_threshold.value != 0;
            const ExPolygons region_slices = to_expolygons(layerm->slices().surfaces);
            const ExPolygons *upper_slices = layer_id + 1 < m_layers.size() ? &m_layers[layer_id + 1]->lslices : nullptr;
            // Flat faces of the model: as sliced (with or without bridges, they are not slopes).
            const ExPolygons flat_faces = intersection_ex(region_slices,
                overhangs_cut_flat_faces(uncut, lower_uncut, lower2_uncut, lower_layer->lslices, upper_slices, enlargement, spacing));
            ExPolygons bridged_area;
            if (bridges) {
                const ExPolygons unsupported = diff_ex(region_slices, lower_layer->lslices, ApplySafetyOffset::Yes);
                if (! unsupported.empty()) {
                    // Rings around an opening that closes further up are slopes, decided on the whole ring: the filter below
                    // breaks a thin ring into arcs, which have no hole any more and were bridged by chords (flat sides).
                    // Holes of the layer that stay open (a screw hole) and float: at least half of the hole's edge over
                    // nothing in the layer below. A hole opening on a supported floor is not one (user, 2026-11-16: the
                    // curved floor of a pocket on Raiser.stl opened into the strip the cut still owed under a 45 degree
                    // chamfer, and the whole strip was kept in one layer as a bridge with overhang perimeters).
                    // The layer below grown by a quarter of a line width: a hole edge right on the edge of the layer below
                    // (a pocket's wall going straight up) is supported, not over air.
                    const Polygons lower_touch = offset(lower_layer->lslices, 0.25f * float(spacing));
                    Polygons open_holes;
                    for (const ExPolygon &island : region_slices)
                        for (const Polygon &hole : island.holes) {
                            Polygon inside = hole;
                            inside.make_counter_clockwise();
                            ExPolygon around(offset(inside, float(spacing)).front());
                            around.holes.push_back(hole);
                            if (overhangs_cut_around_closing_hole(around, upper_slices, spacing))
                                continue;
                            double floating = 0;
                            for (const Polyline &pl : diff_pl(Polylines{ to_polyline(inside) }, lower_touch))
                                floating += pl.length();
                            if (floating >= 0.5 * inside.length())
                                open_holes.push_back(inside);
                        }
                    const Polygons near_open_hole = offset(open_holes, float(spacing));
                    // A ring left around an open hole by a dome closing faster than the slope follows it: the hole's edge is
                    // near the support (within 3 line widths) all around but for gaps under 30 degrees seen from the hole's
                    // center, touches it nowhere, and the layer below was cut next to it. It is left to the slope until it
                    // touches (then kept as it is, below): printed as is it was a full ring of overhang perimeters, bridged
                    // its chords gave flat sides whose overhanging arcs were printed as is in the next layer.
                    Polygons slope_rings;
                    {
                        const Polygons support_near    = offset(lower_layer->lslices, float(3. * spacing));
                        const Polygons support_touched = offset(lower_layer->lslices, 0.25f * float(spacing));
                        for (const Polygon &hole : open_holes) {
                            const bool touched = ! intersection_pl(Polylines{ to_polyline(hole) }, support_touched).empty();
                            if (! touched && intersection(lower_cut_away, offset(hole, float(3. * spacing))).empty())
                                continue;
                            const Vec2d c = hole.centroid().cast<double>();
                            const auto angle_of = [&c](const Point &p) { return std::atan2(double(p.y()) - c.y(), double(p.x()) - c.x()); };
                            // Supported angular intervals [start, start + sweep], swept along each arc.
                            std::vector<std::pair<double, double>> covered;
                            for (const Polyline &arc : intersection_pl(Polylines{ to_polyline(hole) }, support_near)) {
                                if (arc.points.size() < 2)
                                    continue;
                                double start = angle_of(arc.points.front()), sweep = 0, prev = start;
                                for (size_t i = 1; i < arc.points.size(); ++ i) {
                                    const double a = angle_of(arc.points[i]);
                                    double d = a - prev;
                                    while (d > PI) d -= 2. * PI;
                                    while (d < -PI) d += 2. * PI;
                                    sweep += d;
                                    prev = a;
                                }
                                if (sweep < 0) {
                                    start += sweep;
                                    sweep = -sweep;
                                }
                                start = std::fmod(start + 4. * PI, 2. * PI);
                                covered.emplace_back(start, start + sweep);
                            }
                            if (covered.empty())
                                continue;
                            std::sort(covered.begin(), covered.end());
                            double max_gap = 0, reach = covered.front().second;
                            for (size_t i = 1; i < covered.size(); ++ i) {
                                max_gap = std::max(max_gap, covered[i].first - reach);
                                reach   = std::max(reach, covered[i].second);
                            }
                            max_gap = std::max(max_gap, covered.front().first + 2. * PI - reach);
                            if (max_gap < PI / 6. && ! touched)
                                append(slope_rings, offset(hole, float(8 * spacing)));
                        }
                    }
                    for (const ExPolygon &expoly : unsupported) {
                        if (! flat_faces.empty() && diff_ex(ExPolygons{ expoly }, flat_faces).empty())
                            continue;
                        if (overhangs_cut_around_closing_hole(expoly, upper_slices, spacing))
                            continue;
                        if (! slope_rings.empty() && ! intersection(to_polygons(expoly), near_open_hole).empty() &&
                            diff_ex(ExPolygons{ expoly }, union_ex(slope_rings)).empty())
                            continue;
                        // Around a hole that stays open (a screw hole over a counterbore or a countersink, also one the cut
                        // left floating): kept as the model has it, PrusaSlicer bridges it in one layer. No bridges of the
                        // cut beside the hole and across it: bridge layers under a floating hole are "Support floating
                        // holes"' job (user, 2026-10-30; the cut had printed bands and a square around the hole).
                        if (! intersection(to_polygons(expoly), near_open_hole).empty()) {
                            bridged_area.push_back(expoly);
                            continue;
                        }
                        // Small overhangs (thinner than a nozzle) can't be bridges.
                        const ExPolygons wide = intersection_ex(ExPolygons{ expoly },
                            offset2_ex(ExPolygons{ expoly }, -float(max_nozzle / 2), float(max_nozzle), ClipperLib::jtMiter, 5.));
                        for (const ExPolygon &to_bridge : wide)
                            append(bridged_area, overhangs_cut_bridge_coverage(to_bridge, lower_layer->lslices, layer->lslices, upper_slices, spacing, max_bridge));
                    }
                    bridged_area = union_ex(bridged_area);
                }
            }
            if (! flat_faces.empty())
                bridged_area = union_ex(bridged_area, flat_faces);

            // Supported area grown by the slope.
            ExPolygons enlarged_support = offset_ex(supported_area, float(enlargement), ClipperLib::jtRound, round_tolerance);
            enlarged_support = union_safety_offset_ex(enlarged_support);
            ExPolygons max_enlarged = offset_ex(enlarged_support, float(enlargement * 0.5), ClipperLib::jtRound, round_tolerance);
            append(max_enlarged, bridged_area);
            max_enlarged = union_ex(max_enlarged);
            ExPolygons min_enlarged = supported_area;
            append(min_enlarged, offset_ex(enlarged_support, -float(enlargement * 0.5), ClipperLib::jtRound, round_tolerance));
            append(min_enlarged, bridged_area);
            min_enlarged = union_ex(min_enlarged);
            // No zig-zags in the cut outline.
            const double smooth_length = std::max(double(enlargement) * 2, double(max_nozzle) * 2);
            for (ExPolygon &expoly : enlarged_support) {
                overhangs_cut_smoothen(expoly.contour, smooth_length, PI * 5. / 6.);
                for (Polygon &hole : expoly.holes)
                    overhangs_cut_smoothen(hole, smooth_length, PI * 5. / 6.);
            }
            enlarged_support = intersection_ex(enlarged_support, max_enlarged);
            append(enlarged_support, min_enlarged);
            enlarged_support = union_ex(enlarged_support);
            ExPolygons cut = intersection_ex(region_slices, enlarged_support);
            // Outside the holes: as sliced.
            cut = union_ex(cut, diff_ex(region_slices, zone));
            // Floating hole bridge layers (apply_floating_hole_bridges()) are kept as they are.
            if (! layer->floating_hole_zones.empty())
                cut = union_ex(cut, intersection_ex(region_slices, layer->floating_hole_zones));
            overhangs_cut_canonical(cut);
            layerm->m_slices.set(std::move(cut), stInternal);
            modified = true;
        }
        if (modified)
            layer->make_slices();
        lower2_uncut = std::move(lower_uncut);
        lower_uncut  = std::move(uncut);
    }
    return true;
}

} // namespace Slic3r
