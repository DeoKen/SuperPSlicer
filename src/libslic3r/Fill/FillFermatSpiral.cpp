///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
///|/
#include "FillFermatSpiral.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <optional>
#include <utility>

#include "libslic3r/AABBTreeLines.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/ExPolygon.hpp"
#include "libslic3r/Geometry/ConvexHull.hpp"
#include "libslic3r/Geometry/Voronoi.hpp"
#include "libslic3r/Surface.hpp"

namespace Slic3r {

namespace {

// Polyline addressed by the length along it.
struct Path {
    Points              points;
    std::vector<double> at;

    explicit Path(Points &&points_in) : points(std::move(points_in))
    {
        at.reserve(points.size());
        at.emplace_back(0.);
        for (size_t i = 1; i < points.size(); ++ i)
            at.emplace_back(at.back() + (points[i] - points[i - 1]).cast<double>().norm());
    }
    double length() const { return at.back(); }
    Point  point(double t) const
    {
        const size_t i = std::clamp<size_t>(std::upper_bound(at.begin(), at.end(), t) - at.begin(), 1, at.size() - 1);
        const double l = at[i] - at[i - 1];
        const double f = l > 0. ? std::clamp((t - at[i - 1]) / l, 0., 1.) : 0.;
        return (points[i - 1].cast<double>() + f * (points[i] - points[i - 1]).cast<double>()).cast<coord_t>();
    }
    // Append the part from t0 to t1 > t0.
    void append_to(Points &out, double t0, double t1) const
    {
        out.emplace_back(this->point(t0));
        for (auto it = std::upper_bound(at.begin(), at.end(), t0); it != at.end() && *it < t1; ++ it)
            out.emplace_back(points[it - at.begin()]);
        out.emplace_back(this->point(t1));
    }
};

// Closed loop of the concentric pattern.
struct Loop {
    size_t                              level;
    Path                                closed;
    BoundingBox                         bbox;
    AABBTreeLines::LinesDistancer<Line> distancer;

    // After the loop was joined to its parent: cut open, from the line coming from the parent to the line going back.
    std::optional<Path>                 open;
    // Joined loop, entered at first and left at second of this->open.
    struct Child { double begin; double end; size_t loop; };
    std::vector<Child>                  children;
    // Look for places to join the children from the start of this->open, not from its end.
    bool                                from_start { false };
    // Position on this->closed, where this->open starts, and whether it runs in the same direction.
    double                              open_origin { 0. };
    bool                                open_forward { true };

    // Corner on the crease, which the crossings to this loop follow: position on this->closed and turn there in radians,
    // positive to the left.
    struct Corner { double at; double turn; };
    std::optional<Corner>               corner;

    static Points closed_points(const Polygon &polygon) { Points out = polygon.points; out.emplace_back(out.front()); return out; }
    Loop(const Polygon &polygon, size_t level) : level(level), closed(closed_points(polygon)), bbox(get_extents(polygon)), distancer(polygon.lines()) {}

    double position_of_nearest(const Point &p) const
    {
        auto [distance, idx, nearest] = distancer.distance_from_lines_extra<false>(p);
        return closed.at[idx] + (nearest - closed.points[idx].cast<double>()).norm();
    }
    double wrapped(double t) const
    {
        t = std::fmod(t, closed.length());
        return t < 0. ? t + closed.length() : t;
    }
    // The short way around from one position to another, negative backwards.
    double distance_along(double from, double to) const
    {
        const double d = this->wrapped(to - from);
        return d > 0.5 * closed.length() ? d - closed.length() : d;
    }
    Point point_around(double t) const { return closed.point(this->wrapped(t)); }
    // Change of direction around a position, over a length of 2 * reach.
    double turn(double t, double reach) const
    {
        const Vec2d p = this->point_around(t).cast<double>();
        const Vec2d a = p - this->point_around(t - reach).cast<double>();
        const Vec2d b = this->point_around(t + reach).cast<double>() - p;
        return std::atan2(cross2(a, b), a.dot(b));
    }
};

// Find the creases, where the corners of the loops line up from the middle to the outline, and choose the one best suited to hide
// the crossings between the loops: these move by one line from loop to loop, as do the corners of 90 degrees (or sharper) along
// the sides. At wider corners the crossings can't stay next to the crease all the time.
void find_corners(std::vector<Loop> &loops, const std::vector<std::vector<size_t>> &levels, const double spacing)
{
    const double reach = 2. * spacing;
    struct Step { size_t loop; Loop::Corner corner; };
    std::vector<char> visited(loops.size(), false);
    for (size_t level = levels.size(); level -- > 0;)
        for (size_t innermost : levels[level]) {
            if (visited[innermost])
                continue;
            const Loop &first = loops[innermost];
            // The sharpest places of the innermost loop.
            std::vector<Loop::Corner> starts;
            for (size_t i = 0; i + 1 < first.closed.points.size(); ++ i)
                if (const Loop::Corner c { first.closed.at[i], first.turn(first.closed.at[i], std::min(reach, 0.2 * first.closed.length())) }; std::abs(c.turn) > 0.4)
                    starts.emplace_back(c);
            std::sort(starts.begin(), starts.end(), [](const auto &l, const auto &r) { return std::abs(l.turn) > std::abs(r.turn); });
            std::vector<Loop::Corner> corners;
            for (const Loop::Corner &c : starts)
                if (corners.size() < 12 && std::none_of(corners.begin(), corners.end(), [&](const Loop::Corner &o) { return std::abs(first.distance_along(o.at, c.at)) < reach; }))
                    corners.emplace_back(c);

            std::vector<Step> best;
            double            best_score = std::numeric_limits<double>::max();
            for (const Loop::Corner &corner : corners) {
                std::vector<Step> chain { { innermost, corner } };
                Vec2d  p         = first.point_around(corner.at).cast<double>();
                Vec2d  direction = Vec2d::Zero();
                double score     = 0.;
                for (size_t l = level; l -- > 0;) {
                    // Follow the crease outwards. Where the outline is rounded, straight on.
                    const Point expected = (p + direction).cast<coord_t>();
                    size_t      next     = loops.size();
                    double      nearest  = 3. * spacing;
                    for (size_t i : levels[l]) {
                        BoundingBox bbox = loops[i].bbox;
                        bbox.offset(nearest);
                        if (bbox.contains(expected))
                            if (const double d = loops[i].distancer.distance_from_lines<false>(expected); d < nearest) {
                                nearest = d;
                                next    = i;
                            }
                    }
                    if (next == loops.size())
                        break;
                    const Loop  &loop   = loops[next];
                    const double center = loop.position_of_nearest(expected);
                    Loop::Corner found { center, 0. };
                    double       found_score = - std::numeric_limits<double>::max();
                    auto         consider    = [&](double at) {
                        const double turn  = loop.turn(at, reach);
                        const double value = std::abs(turn) - 0.2 * std::abs(loop.distance_along(center, at)) / spacing;
                        if (value > found_score) {
                            found_score = value;
                            found       = { loop.wrapped(at), turn };
                        }
                    };
                    for (int i = -12; i <= 12; ++ i)
                        consider(center + 0.25 * i * spacing);
                    // Exactly at the corners too.
                    for (int side : { 0, 1 }) {
                        const double base = loop.wrapped(center - 3. * spacing) - side * loop.closed.length();
                        for (auto it = std::lower_bound(loop.closed.at.begin(), loop.closed.at.end(), base); it != loop.closed.at.end() && *it <= base + 6. * spacing; ++ it)
                            consider(*it);
                    }
                    const Vec2d q = loop.point_around(found.at).cast<double>();
                    if (Vec2d d = q - p; d.norm() > 0.)
                        direction = d.norm() > 2. * spacing ? Vec2d(d.normalized() * 2. * spacing) : d;
                    p = q;
                    score += std::max(0., 1. - std::tan(0.5 * std::min(std::abs(found.turn), 0.5 * M_PI)));
                    chain.push_back({ next, found });
                }
                // A crease reaching further to the outside is better than a short one.
                score = (score + double(level + 1 - chain.size())) / double(std::max<size_t>(level, 1));
                if (score < best_score) {
                    best_score = score;
                    best       = std::move(chain);
                }
            }
            for (const Step &step : best) {
                if (! visited[step.loop] && best_score < 0.7)
                    loops[step.loop].corner = step.corner;
                visited[step.loop] = true;
            }
        }
}

// Join child to parent by two lines a line spacing apart, next to the crease if there is one, else as close as possible to one end of parent: to the end of one loop, to the
// start of the next one and so on. With that the crossing moves by a line from loop to loop, always to the same side, and each of
// the lines coming in and going out crosses one loop, follows the next one all the way around and so on: a Fermat spiral.
// Always at the same end, the line would turn back after every loop.
bool join(std::vector<Loop> &loops, size_t parent_idx, size_t child_idx, const double spacing)
{
    Loop       &parent = loops[parent_idx];
    Loop       &child  = loops[child_idx];
    const Path &path   = *parent.open;

    BoundingBox near_child = child.bbox;
    near_child.offset(1.5 * spacing);
    if (! near_child.overlap(parent.bbox))
        return false;

    const double length = child.closed.length();
    // Cut of the child for a crossing at begin on the open parent.
    struct Cut { double begin; double t0; double t1; bool forward; };
    auto try_at = [&](const double begin, const double distance_min, const double distance_max, const double width_min) -> std::optional<Cut> {
        const double end = begin + spacing;
        if (begin < 0. || end > path.length() ||
            std::any_of(parent.children.begin(), parent.children.end(), [&](const Loop::Child &c) { return begin < c.end - 1. && end > c.begin + 1.; }))
            return {};
        auto parallel = [&](double t) {
            const Point p = path.point(t);
            if (! near_child.contains(p))
                return false;
            const double d = child.distancer.distance_from_lines<false>(p);
            return d >= distance_min * spacing && d <= distance_max * spacing;
        };
        if (! parallel(begin) || ! parallel(end) || ! parallel(0.5 * (begin + end)))
            return {};
        if ((path.point(end) - path.point(begin)).cast<double>().norm() < 0.8 * spacing)
            return {};
        const double t0 = child.position_of_nearest(path.point(begin));
        const double t1 = child.position_of_nearest(path.point(end));
        // From t0 to t1 the long way around.
        const double forward = child.wrapped(t1 - t0);
        const double cut     = std::min(forward, length - forward);
        if (cut < width_min * spacing || cut > 1.5 * spacing)
            return {};
        return Cut { begin, t0, t1, forward > 0.5 * length };
    };
    auto apply = [&](const Cut &cut, bool at_start) {
        Points points;
        auto   around = [&](double from, double to) {
            if (from < to)
                child.closed.append_to(points, from, to);
            else {
                child.closed.append_to(points, from, length);
                child.closed.append_to(points, 0., to);
            }
        };
        if (cut.forward)
            around(cut.t0, cut.t1);
        else {
            around(cut.t1, cut.t0);
            std::reverse(points.begin(), points.end());
        }
        points.erase(std::unique(points.begin(), points.end()), points.end());
        if (points.size() < 2)
            return false;
        child.open.emplace(std::move(points));
        child.open_origin  = cut.t0;
        child.open_forward = cut.forward;
        child.from_start   = ! at_start;
        parent.children.push_back({ cut.begin, cut.begin + spacing, child_idx });
        return true;
    };

    if (child.corner) {
        // Next to the crease.
        const Loop::Corner &corner  = *child.corner;
        const double        at      = parent.position_of_nearest(child.closed.point(corner.at));
        const double        nearest = parent.wrapped(parent.open_forward ? at - parent.open_origin : parent.open_origin - at);
        std::optional<Cut>  best;
        bool                best_at_start = false;
        double              best_cost     = std::numeric_limits<double>::max();
        // Also exactly at the ends of the parent: next to a corner of 90 degrees that is the only place which keeps the distance.
        std::vector<double> begins { 0., path.length() - spacing };
        for (int i = -60; i <= 60; ++ i)
            begins.emplace_back(nearest + (0.1 * i - 0.5) * spacing);
        for (const double begin : begins) {
            const std::optional<Cut> cut = try_at(begin, 0.8, 1.2, 0.8);
            if (! cut)
                continue;
            const double x0       = child.distance_along(corner.at, cut->t0);
            const double x1       = child.distance_along(corner.at, cut->t1);
            const double x        = 0.5 * (x0 + x1);
            const double distance = std::abs(std::abs(x) - 0.5 * spacing) / spacing;
            // The corner comes closer to the crossings on the sides getting shorter from loop to loop, so these have to move away.
            const bool   shorter  = (corner.turn > 0.) == (child.level > parent.level);
            const double to_start = begin;
            const double to_end   = path.length() - begin - spacing;
            for (bool at_start : { false, true }) {
                // Close to an end of the parent the crossing can only go on from there.
                if (std::min(to_start, to_end) < 4. * spacing && at_start != (to_start < to_end))
                    continue;
                // At the end of the parent the next crossings move towards x0, at the start towards x1.
                const bool away = ((at_start ? x1 - x0 : x0 - x1) > 0.) == (x > 0.);
                const double cost = distance + (at_start != parent.from_start ? 1. : 0.) + (away != shorter ? 0.5 : 0.);
                if (cost < best_cost - 1e-6) {
                    best_cost     = cost;
                    best          = cut;
                    best_at_start = at_start;
                }
            }
        }
        if (best && apply(*best, best_at_start))
            return true;
    }

    // At first at straight parallel sides, then also at tiny or sharp loops.
    for (const auto &[distance_min, distance_max, width_min] : { std::make_tuple(0.8, 1.2, 0.8), std::make_tuple(0.5, 1.5, 0.3) })
        for (double offset = 0.; offset + spacing <= path.length(); offset += 0.5 * spacing)
            if (const std::optional<Cut> cut = try_at(parent.from_start ? offset : path.length() - offset - spacing, distance_min, distance_max, width_min);
                cut && apply(*cut, parent.from_start))
                return true;
    return false;
}

// Join as many of the loops as possible, starting from the outer ones.
Polylines connect_loops(std::vector<Loop> &loops, const double spacing, const double clip_end)
{
    Polylines         out;
    // Loops by level.
    std::vector<std::vector<size_t>> levels;
    for (size_t i = 0; i < loops.size(); ++ i) {
        if (levels.size() <= loops[i].level)
            levels.resize(loops[i].level + 1);
        levels[loops[i].level].emplace_back(i);
    }
    find_corners(loops, levels, spacing);

    for (size_t root = 0; root < loops.size(); ++ root) {
        if (loops[root].open)
            continue;
        {
            // Open the root next to the crease, or without one on its longest side, with a gap not to print its ends over each other. The crossing moves backwards
            // along the side from loop to loop, leave it room before the corner.
            const Path &closed  = loops[root].closed;
            size_t      longest = 1;
            for (size_t i = 2; i < closed.at.size(); ++ i)
                if (closed.at[i] - closed.at[i - 1] > closed.at[longest] - closed.at[longest - 1])
                    longest = i;
            const double gap    = std::min(0.5 * closed.length(), clip_end);
            double       start  = closed.at[longest - 1] + 0.75 * (closed.at[longest] - closed.at[longest - 1]);
            if (const std::optional<Loop::Corner> &corner = loops[root].corner) {
                // The next crossing goes before the gap, at a corner to the left on the side before it, else on the side after it.
                const double room = std::clamp(std::tan(0.5 * std::min(std::abs(corner->turn), 0.6 * M_PI)), 0.3, 1.5) * spacing;
                start = loops[root].wrapped(corner->turn > 0. ? corner->at - room + gap : corner->at + room + spacing + gap);
            }
            const double stop   = start - gap;
            Points points;
            closed.append_to(points, start, closed.length());
            if (stop > 0.)
                closed.append_to(points, 0., stop);
            else {
                points.clear();
                closed.append_to(points, start, closed.length() + stop);
            }
            points.erase(std::unique(points.begin(), points.end()), points.end());
            loops[root].open.emplace(std::move(points));
            loops[root].open_origin = start;
        }
        // Parents first.
        std::vector<size_t> order;
        std::vector<size_t> stack { root };
        while (! stack.empty()) {
            const size_t parent = stack.back();
            stack.pop_back();
            order.emplace_back(parent);
            const size_t level = loops[parent].level;
            // The next loops inside first, then those around a hole and the ones further out again.
            for (size_t l : { level + 1, level, level - 1 })
                if (l < levels.size())
                    for (size_t child : levels[l])
                        if (! loops[child].open && join(loops, parent, child, spacing))
                            stack.emplace_back(child);
        }
        // Put the children into their parents.
        std::vector<Points> joined(loops.size());
        for (auto it = order.rbegin(); it != order.rend(); ++ it) {
            Loop &loop = loops[*it];
            std::sort(loop.children.begin(), loop.children.end(), [](const auto &l, const auto &r) { return l.begin < r.begin; });
            Points &points = joined[*it];
            double  last   = 0.;
            for (const Loop::Child &child : loop.children) {
                loop.open->append_to(points, last, child.begin);
                append(points, std::move(joined[child.loop]));
                last = child.end;
            }
            loop.open->append_to(points, last, loop.open->length());
        }
        Polyline polyline(std::move(joined[root]));
        polyline.remove_duplicate_points();
        if (polyline.size() > 1)
            out.emplace_back(std::move(polyline));
    }
    return out;
}

// Width of the narrowest strip the outline fits into, at any angle.
double narrowest_width(const ExPolygon &region)
{
    Polygon hull = Geometry::convex_hull(region.contour.points);
    // Every side is compared with every point.
    hull.douglas_peucker(scaled<double>(0.005));
    double  out  = std::numeric_limits<double>::max();
    for (const Line &side : hull.lines()) {
        const Vec2d a = side.a.cast<double>();
        const Vec2d v = (side.b - side.a).cast<double>().normalized();
        double      w = 0.;
        for (const Point &p : hull.points)
            w = std::max(w, std::abs(cross2(v, Vec2d(p.cast<double>() - a))));
        out = std::min(out, w);
    }
    return out;
}

// By rounding, offsets of complex outlines very rarely reach far outside of the area they were made from.
bool reaches_outside(const ExPolygons &areas, const ExPolygons &within)
{
    // Slivers along the outline and tips of corners are fine.
    const ExPolygons outside = diff_ex(areas, within);
    return std::any_of(outside.begin(), outside.end(), [](const ExPolygon &o) {
        return o.area() > Slic3r::sqr(scaled<double>(0.25)) && 2. * o.area() > scaled<double>(0.01) * o.contour.length();
    });
}

ExPolygons clip_outside(ExPolygons &&areas, const ExPolygons &within)
{
    return reaches_outside(areas, within) ? intersection_ex(areas, within) : std::move(areas);
}

// Opening of areas inside of region, with another radius where the result reaches outside. Clipped only if that doesn't help
// either, clipping may leave points almost on top of each other.
ExPolygons opening_inside(const ExPolygons &areas, const double radius, const ExPolygon &region)
{
    const ExPolygons within { region };
    ExPolygons       out;
    for (double factor : { 1., 0.97, 1.03, 0.9 })
        if (out = opening_ex(areas, float(factor * radius)); ! reaches_outside(out, within))
            return out;
    return clip_outside(std::move(out), within);
}

// ExPolygon::medial_axis() may crash if there is no valid Voronoi diagram.
void medial_axis(const ExPolygon &area, const double width_min, const double width_max, ThickPolylines &out)
{
    auto valid = [](const ExPolygon &expolygon) {
        Lines                    lines = expolygon.lines();
        Geometry::VoronoiDiagram diagram;
        diagram.construct_voronoi(lines.begin(), lines.end());
        return diagram.is_valid();
    };
    if (valid(area))
        area.medial_axis(width_min, width_max, &out);
    else
        for (const ExPolygon &closed : closing_ex(ExPolygons{ area }, float(10. * SCALED_EPSILON)))
            if (valid(closed))
                closed.medial_axis(width_min, width_max, &out);
}

// Straight line through the middle of a compact area along its longer direction, with a width giving the area of the area.
std::optional<std::pair<Line, double>> line_through(const ExPolygon &area, const double width_min, const double width_max)
{
    // Direction of the longest side of the narrowest box around it.
    const Polygon hull  = Geometry::convex_hull(area.contour.points);
    Vec2d         along = Vec2d::UnitX();
    double        best  = std::numeric_limits<double>::max();
    for (const Line &side : hull.lines()) {
        const Vec2d v = (side.b - side.a).cast<double>().normalized();
        double min_l = std::numeric_limits<double>::max(), max_l = - min_l, min_w = min_l, max_w = - min_l;
        for (const Point &p : hull.points) {
            const Vec2d  q = p.cast<double>();
            const double l = v.dot(q), w = cross2(v, q);
            min_l = std::min(min_l, l); max_l = std::max(max_l, l);
            min_w = std::min(min_w, w); max_w = std::max(max_w, w);
        }
        if (const double box = (max_l - min_l) * (max_w - min_w); box < best) {
            best  = box;
            along = max_l - min_l >= max_w - min_w ? v : Vec2d(- v.y(), v.x());
        }
    }
    const Vec2d  center = area.contour.centroid().cast<double>();
    const double reach  = get_extents(area).size().cast<double>().norm();
    const Line   cut((center - along * reach).cast<coord_t>(), (center + along * reach).cast<coord_t>());
    Polyline     longest;
    for (Polyline &piece : intersection_pl(Polylines{ Polyline(cut.a, cut.b) }, area))
        if (longest.empty() || piece.length() > longest.length())
            longest = std::move(piece);
    if (longest.size() < 2)
        return {};
    const double length = longest.length();
    const double width  = std::clamp(area.area() / length, width_min, width_max);
    // Keep the ends of the line inside, short areas still get a dot.
    const double clip   = std::min(0.25 * width, 0.25 * length);
    const Vec2d  a      = longest.first_point().cast<double>();
    const Vec2d  b      = longest.last_point().cast<double>();
    const Vec2d  v      = (b - a).normalized() * clip;
    return std::make_pair(Line((a + v).cast<coord_t>(), (b - v).cast<coord_t>()), width);
}

} // namespace

Polylines FillFermatSpiral::fill_surface(const Surface *surface, const FillParams &params)
{
    m_polyline_spacings.clear();
    const coordf_t line_spacing = this->spacing;
    Polylines      polylines_out;

    for (const ExPolygon &region : offset_ex(surface->expolygon, float(scale_(this->overlap)))) {
        // A whole number of loops fits into the narrower side.
        const double width   = unscaled<double>(narrowest_width(region));
        const double n_loops = std::max(1., std::round(0.5 * width / line_spacing));
        const double fitted  = std::clamp(0.5 * width / n_loops, 0.9 * line_spacing, 1.1 * line_spacing);
        // Slightly less, not to lose the last loop by rounding: 0.02 mm over the whole width.
        const double s       = scale_(fitted - std::max(1e-3 * fitted, 0.01 / n_loops));

        // Checked only where the area grows, the check takes longer than the offset.
        auto shrunk = [&region](ExPolygons &&areas, const ExPolygons &from) {
            return area(areas) > area(from) ? clip_outside(std::move(areas), { region }) : std::move(areas);
        };
        std::vector<Loop> loops;
        ExPolygons        gaps;
        ExPolygons        rest { region };
        for (size_t level = 0; ! rest.empty(); ++ level) {
            // Center lines of the loops, only where both sides of a loop fit.
            const ExPolygons centers = shrunk(offset2_ex(rest, float(- s), float(0.5 * s)), rest);
            append(gaps, diff_ex(rest, offset_ex(centers, float(0.5 * s))));
            ExPolygons next = shrunk(offset_ex(centers, float(- 0.5 * s)), centers);
            for (const ExPolygon &center : centers) {
                for (const Polygon &full : to_polygons(center)) {
                    Polygon polygon = full;
                    polygon.douglas_peucker(scale_(params.resolution));
                    if (polygon.size() > 2 && polygon.length() > 2. * s)
                        loops.emplace_back(polygon, level);
                    else
                        // Too small for a loop, filled as a gap.
                        append(gaps, intersection_ex(offset(full.split_at_first_point(), float(0.5 * s)), rest));
                }
            }
            rest = std::move(next);
        }

        Polylines lines = connect_loops(loops, s, std::max<double>(this->loop_clipping, 0.25 * s));
        m_polyline_spacings.insert(m_polyline_spacings.end(), lines.size(), unscaled<double>(s));
        append(polylines_out, std::move(lines));

        // The gaps in the middle and in corners, up to two lines wide, as the gap fill between perimeters.
        const double gap_min = 0.3 * s;
        const double gap_max = 2. * s;
        // Simplified, the Voronoi diagram may fail with points almost on top of each other.
        gaps = expolygons_simplify(opening_inside(union_ex(gaps), 0.5 * gap_min, region), scale_(params.resolution));
        ThickPolylines thick;
        // The ends of the medial axis reach the border.
        auto remove_short = [s](ThickPolylines &lines) {
            lines.erase(std::remove_if(lines.begin(), lines.end(), [s](const ThickPolyline &line) { return line.length() < s; }), lines.end());
        };
        // What the lines leave of the gaps.
        auto uncovered = [&region, s, gap_min, gap_max](const ExPolygons &areas, const ThickPolylines &lines) {
            Polygons covered;
            for (const ThickPolyline &line : lines)
                for (size_t i = 0; i + 1 < line.points.size(); ++ i)
                    append(covered, offset(Polyline(line.points[i], line.points[i + 1]), float(0.5 * std::clamp(0.5 * (line.width[2 * i] + line.width[2 * i + 1]), gap_min, gap_max))));
            ExPolygons out = opening_inside(covered.empty() ? areas : diff_ex(areas, union_(covered)), 0.25 * s, region);
            out.erase(std::remove_if(out.begin(), out.end(), [s](const ExPolygon &area) { return area.area() < 0.3 * s * s; }), out.end());
            return out;
        };
        for (const ExPolygon &gap : gaps)
            medial_axis(gap, gap_min, gap_max + SCALED_EPSILON, thick);
        remove_short(thick);
        gaps = uncovered(gaps, thick);
        // The medial axis leaves out short areas and those wider than two lines: where gaps meet, or by rounding.
        for (int i = 0; i < 4 && ! gaps.empty(); ++ i) {
            ThickPolylines added;
            for (const ExPolygon &gap : gaps) {
                ThickPolylines lines;
                const Point    size = get_extents(gap).size();
                if (i < 2 && std::max(size.x(), size.y()) > 5. * s) {
                    // It also breaks up at round gaps with many corners, then once more with less of them.
                    for (const ExPolygon &simplified : i == 0 ? ExPolygons{ gap } : gap.simplify(0.15 * s))
                        medial_axis(simplified, gap_min, 1.5 * gap_max, lines);
                    remove_short(lines);
                }
                if (lines.empty())
                    if (const auto line = line_through(gap, gap_min, gap_max); line && line->first.length() > SCALED_EPSILON) {
                        lines.emplace_back();
                        lines.back().points = { line->first.a, line->first.b };
                        lines.back().width  = { line->second, line->second };
                    }
                // The branches of the medial axis overlap where they meet, don't print more than the gap takes.
                double printed = 0.;
                for (const ThickPolyline &line : lines)
                    for (size_t j = 0; j + 1 < line.points.size(); ++ j)
                        printed += (line.points[j + 1] - line.points[j]).cast<double>().norm() * 0.5 * (line.width[2 * j] + line.width[2 * j + 1]);
                if (const double scale = gap.area() / printed; scale < 1.)
                    for (ThickPolyline &line : lines)
                        for (coordf_t &width : line.width)
                            width *= scale;
                append(added, std::move(lines));
            }
            gaps = uncovered(gaps, added);
            append(thick, std::move(added));
        }
        Point last = polylines_out.empty() ? region.contour.points.front() : polylines_out.back().last_point();
        while (! thick.empty()) {
            size_t best    = 0;
            bool   reverse = false;
            double best_d2 = std::numeric_limits<double>::max();
            for (size_t i = 0; i < thick.size(); ++ i)
                for (bool r : { false, true })
                    if (const double d2 = ((r ? thick[i].last_point() : thick[i].first_point()) - last).cast<double>().squaredNorm(); d2 < best_d2) {
                        best_d2 = d2;
                        best    = i;
                        reverse = r;
                    }
            ThickPolyline line = std::move(thick[best]);
            thick.erase(thick.begin() + best);
            if (reverse)
                line.reverse();
            last = line.last_point();
            // Pieces of constant width.
            Polyline piece;
            double   piece_width = 0.;
            auto     flush = [&]() {
                if (piece.size() > 1) {
                    polylines_out.emplace_back(std::move(piece));
                    m_polyline_spacings.emplace_back(unscaled<double>(piece_width));
                }
                piece.points.clear();
            };
            for (size_t i = 0; i + 1 < line.points.size(); ++ i) {
                const Vec2d  a     = line.points[i].cast<double>();
                const Vec2d  v     = line.points[i + 1].cast<double>() - a;
                const double w0    = line.width[2 * i];
                const double w1    = line.width[2 * i + 1];
                const int    parts = std::max(1, int(std::ceil(std::abs(w1 - w0) / (0.15 * s))));
                for (int j = 0; j < parts; ++ j) {
                    const double w = std::clamp(w0 + (w1 - w0) * (j + 0.5) / parts, gap_min, gap_max);
                    const Point  p = (a + v * (double(j) / parts)).cast<coord_t>();
                    const Point  q = (a + v * (double(j + 1) / parts)).cast<coord_t>();
                    if (p == q)
                        continue;
                    if (piece.empty() || std::abs(w - piece_width) > 0.1 * s) {
                        flush();
                        piece.points.emplace_back(p);
                        piece_width = w;
                    }
                    piece.points.emplace_back(q);
                }
            }
            flush();
        }
    }
    this->spacing = line_spacing;
    return polylines_out;
}

} // namespace Slic3r
