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

    static Points closed_points(const Polygon &polygon) { Points out = polygon.points; out.emplace_back(out.front()); return out; }
    Loop(const Polygon &polygon, size_t level) : level(level), closed(closed_points(polygon)), bbox(get_extents(polygon)), distancer(polygon.lines()) {}

    double position_of_nearest(const Point &p) const
    {
        auto [distance, idx, nearest] = distancer.distance_from_lines_extra<false>(p);
        return closed.at[idx] + (nearest - closed.points[idx].cast<double>()).norm();
    }
};

// Join child to parent by two lines a line spacing apart, as close as possible to one end of parent: to the end of one loop, to the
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

    // At first at straight parallel sides, then also at tiny or sharp loops.
    for (const auto &[distance_min, distance_max, width_min] : { std::make_tuple(0.8, 1.2, 0.8), std::make_tuple(0.5, 1.5, 0.3) })
        for (double offset = 0.; offset + spacing <= path.length(); offset += 0.5 * spacing) {
            const double begin = parent.from_start ? offset : path.length() - offset - spacing;
            const double end   = begin + spacing;
            if (std::any_of(parent.children.begin(), parent.children.end(), [&, b = begin, e = end](const Loop::Child &c) { return b < c.end - 1. && e > c.begin + 1.; }))
                continue;
            auto parallel = [&, dmin = distance_min * spacing, dmax = distance_max * spacing](double t) {
                const Point p = path.point(t);
                if (! near_child.contains(p))
                    return false;
                const double d = child.distancer.distance_from_lines<false>(p);
                return d >= dmin && d <= dmax;
            };
            if (! parallel(begin) || ! parallel(end) || ! parallel(0.5 * (begin + end)))
                continue;
            if ((path.point(end) - path.point(begin)).cast<double>().norm() < 0.8 * spacing)
                continue;
            const double length = child.closed.length();
            const double t0     = child.position_of_nearest(path.point(begin));
            const double t1     = child.position_of_nearest(path.point(end));
            // From t0 to t1 the long way around.
            double forward = t1 - t0;
            if (forward < 0.)
                forward += length;
            const double cut = std::min(forward, length - forward);
            if (cut < width_min * spacing || cut > 1.5 * spacing)
                continue;
            Points points;
            auto   around = [&](double from, double to) {
                if (from < to)
                    child.closed.append_to(points, from, to);
                else {
                    child.closed.append_to(points, from, length);
                    child.closed.append_to(points, 0., to);
                }
            };
            if (forward > 0.5 * length)
                around(t0, t1);
            else {
                around(t1, t0);
                std::reverse(points.begin(), points.end());
            }
            points.erase(std::unique(points.begin(), points.end()), points.end());
            if (points.size() < 2)
                continue;
            child.open.emplace(std::move(points));
            child.from_start = ! parent.from_start;
            parent.children.push_back({ begin, end, child_idx });
            return true;
        }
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

    for (size_t root = 0; root < loops.size(); ++ root) {
        if (loops[root].open)
            continue;
        {
            // Open the root on its longest side, with a gap not to print its ends over each other. The crossing moves backwards
            // along the side from loop to loop, leave it room before the corner.
            const Path &closed  = loops[root].closed;
            size_t      longest = 1;
            for (size_t i = 2; i < closed.at.size(); ++ i)
                if (closed.at[i] - closed.at[i - 1] > closed.at[longest] - closed.at[longest - 1])
                    longest = i;
            const double start  = closed.at[longest - 1] + 0.75 * (closed.at[longest] - closed.at[longest - 1]);
            const double stop   = start - std::min(0.5 * closed.length(), clip_end);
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

} // namespace

Polylines FillFermatSpiral::fill_surface(const Surface *surface, const FillParams &params)
{
    m_polyline_spacings.clear();
    const coordf_t line_spacing = this->spacing;
    Polylines      polylines_out;

    for (const ExPolygon &region : offset_ex(surface->expolygon, float(scale_(this->overlap)))) {
        // A whole number of loops fits into the narrower side.
        const Point  size    = get_extents(region).size();
        const double width   = unscaled<double>(std::min(size.x(), size.y()));
        const double n_loops = std::max(1., std::round(0.5 * width / line_spacing));
        const double fitted  = std::clamp(0.5 * width / n_loops, 0.9 * line_spacing, 1.1 * line_spacing);
        // Slightly less, not to lose the last loop by rounding.
        const double s       = scale_(fitted) * (1. - 1e-3);

        std::vector<Loop> loops;
        ExPolygons        gaps;
        ExPolygons        rest { region };
        for (size_t level = 0; ! rest.empty(); ++ level) {
            // Center lines of the loops, only where both sides of a loop fit.
            const ExPolygons centers = offset2_ex(rest, float(- s), float(0.5 * s));
            append(gaps, diff_ex(rest, offset_ex(centers, float(0.5 * s))));
            ExPolygons next = offset_ex(centers, float(- 0.5 * s));
            for (const ExPolygon &center : centers) {
                for (Polygon polygon : to_polygons(center)) {
                    polygon.douglas_peucker(scale_(params.resolution));
                    if (polygon.size() > 2 && polygon.length() > 2. * s)
                        loops.emplace_back(polygon, level);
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
        ThickPolylines thick;
        for (const ExPolygon &gap : opening_ex(union_ex(gaps), float(0.5 * gap_min)))
            gap.medial_axis(gap_min, gap_max + SCALED_EPSILON, &thick);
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
            // The ends of the medial axis reach the border.
            if (line.length() < s)
                continue;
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
                    const double w = std::max(gap_min, w0 + (w1 - w0) * (j + 0.5) / parts);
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
