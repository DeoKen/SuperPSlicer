///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
///|/
#include "FillFermatSpiral.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <optional>
#include <set>
#include <tuple>
#include <utility>

#include "libslic3r/AABBTreeLines.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/ExPolygon.hpp"
#include "libslic3r/Geometry/ConvexHull.hpp"
#include "libslic3r/Geometry/Voronoi.hpp"
#include "libslic3r/Surface.hpp"

namespace Slic3r {

namespace {

double angle_between(const Vec2d &a, const Vec2d &b) { return std::atan2(cross2(a, b), a.dot(b)); }

// Points of a line and the width of the line from each of them to the next one, as a part of the line spacing.
struct WideLine {
    Points              points;
    std::vector<double> widths;

    void add(const Point &p, double width)
    {
        if (! points.empty() && points.back() == p)
            widths.back() = width;
        else {
            points.emplace_back(p);
            widths.emplace_back(width);
        }
    }
    void add(const WideLine &other)
    {
        for (size_t i = 0; i < other.points.size(); ++ i)
            this->add(other.points[i], other.widths[i]);
    }
    void reverse()
    {
        std::reverse(points.begin(), points.end());
        std::reverse(widths.begin(), widths.end());
        if (! widths.empty())
            std::rotate(widths.begin(), widths.begin() + 1, widths.end());
    }
};

// Polyline addressed by the length along it.
struct Path {
    Points              points;
    std::vector<double> at;
    // Empty: one line spacing.
    std::vector<double> widths;

    Path() = default;
    explicit Path(WideLine &&line) : Path(std::move(line.points)) { widths = std::move(line.widths); }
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
    void append_to(WideLine &out, double t0, double t1) const
    {
        size_t i     = std::clamp<size_t>(std::upper_bound(at.begin(), at.end(), t0) - at.begin(), 1, at.size() - 1);
        auto   width = [this](size_t i) { return widths.empty() ? 1. : widths[i]; };
        out.add(this->point(t0), width(i - 1));
        for (; i < at.size() && at[i] < t1; ++ i)
            out.add(points[i], width(i));
        out.add(this->point(t1), 1.);
    }
};

// Path to search for the position next to a point. In floating point: with integer coordinates the squared distances overflow in the
// search tree and each search takes all of the lines.
struct SearchPath : public Path {
    AABBTreeLines::LinesDistancer<Linef> distancer;

    explicit SearchPath(Path &&path) : Path(std::move(path)), distancer(lines(points)) {}
    static Linesf lines(const Points &points)
    {
        Linesf out;
        out.reserve(points.size());
        for (size_t i = 0; i + 1 < points.size(); ++ i)
            out.emplace_back(points[i].cast<double>(), points[i + 1].cast<double>());
        return out;
    }
    double distance(const Vec2d &p) const { return distancer.distance_from_lines<false>(p); }
    // Distance to a point and the position nearest to it.
    std::pair<double, double> nearest(const Vec2d &p) const
    {
        auto [distance, idx, nearest] = distancer.distance_from_lines_extra<false>(p);
        return { distance, at[idx] + (nearest - points[idx].cast<double>()).norm() };
    }
};

// Closed loop of the concentric pattern, with the deeper loops on its left: outlines run counter-clockwise, holes clockwise.
struct Loop {
    size_t      level;
    SearchPath  closed;
    BoundingBox bbox;

    static Points closed_points(const Polygon &polygon) { Points out = polygon.points; out.emplace_back(out.front()); return out; }
    Loop(const Polygon &polygon, size_t level) : level(level), closed(Path(closed_points(polygon))), bbox(get_extents(polygon)) {}

    double length() const { return closed.length(); }
    // Distance towards the deeper loops, negative on the other side.
    double depth(const Vec2d &p) const
    {
        auto [distance, idx, nearest] = closed.distancer.distance_from_lines_extra<false>(p);
        const size_t n      = closed.points.size() - 1;
        auto         normal = [this](size_t i) {
            const Vec2d v = (closed.points[i + 1] - closed.points[i]).cast<double>().normalized();
            return Vec2d(- v.y(), v.x());
        };
        Vec2d side = normal(idx);
        // At a corner both of its lines count.
        if ((nearest - closed.points[idx].cast<double>()).squaredNorm() < 1.)
            side += normal((idx + n - 1) % n);
        else if ((nearest - closed.points[idx + 1].cast<double>()).squaredNorm() < 1.)
            side += normal((idx + 1) % n);
        return side.dot(p - nearest) < 0. ? - distance : distance;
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
        return angle_between(p - this->point_around(t - reach).cast<double>(), this->point_around(t + reach).cast<double>() - p);
    }
};

// Part of a loop around a position in one of both directions. at: distance from that position, negative before it.
struct Stretch {
    std::vector<Vec2d>  points;
    std::vector<double> at;

    // Directions of the lines multiplied by bend, continuous along the stretch, the one at the middle at most 180 degrees from near.
    std::vector<double> directions(const int bend, const double near) const
    {
        std::vector<double> out;
        out.reserve(points.size());
        for (size_t i = 0; i + 1 < points.size(); ++ i) {
            const Vec2d v = points[i + 1] - points[i];
            out.emplace_back(i == 0 ? bend * std::atan2(v.y(), v.x()) : out.back() + bend * angle_between(points[i] - points[i - 1], v));
        }
        const double turns = std::round((out[this->line_at(0.)] - near) / (2. * M_PI)) * 2. * M_PI;
        for (double &d : out)
            d -= turns;
        return out;
    }
    size_t line_at(double t) const { return std::clamp<size_t>(std::upper_bound(at.begin(), at.end(), t) - at.begin(), 1, at.size() - 1) - 1; }
};

Stretch stretch(const Loop &loop, const double center, const double before, const double after, const bool forward)
{
    const double length = loop.length();
    const double begin  = center - (forward ? before : after);
    const double end    = center + (forward ? after : before);
    Stretch      out;
    auto add = [&](double t, const Point &p) {
        out.points.emplace_back(p.cast<double>());
        out.at.emplace_back(forward ? t - center : center - t);
    };
    // Points almost on top of each other have no direction.
    const double tiny = scaled<double>(0.003);
    const size_t n    = loop.closed.points.size() - 1;
    double       base = std::floor(begin / length) * length;
    size_t       i    = std::upper_bound(loop.closed.at.begin(), loop.closed.at.end(), begin - base + tiny) - loop.closed.at.begin();
    double       last = begin;
    add(begin, loop.point_around(begin));
    for (;; ++ i) {
        if (i >= n) {
            i    -= n;
            base += length;
        }
        const double t = base + loop.closed.at[i];
        if (t >= end - tiny)
            break;
        if (t > last + tiny) {
            add(t, loop.closed.points[i]);
            last = t;
        }
    }
    add(end, loop.point_around(end));
    if (! forward) {
        std::reverse(out.points.begin(), out.points.end());
        std::reverse(out.at.begin(), out.at.end());
    }
    return out;
}

// Row of loops next to each other, from the middle outwards. Where a loop splits in two, the row goes on with the deeper half.
using Row = std::vector<size_t>;

std::vector<Row> make_rows(const std::vector<Loop> &loops, const double spacing)
{
    std::vector<std::vector<size_t>> levels;
    for (size_t i = 0; i < loops.size(); ++ i) {
        if (levels.size() <= loops[i].level)
            levels.resize(loops[i].level + 1);
        levels[loops[i].level].emplace_back(i);
    }
    // The loop further out next to most of a loop.
    auto outer = [&](size_t idx) -> std::optional<size_t> {
        const Loop &loop = loops[idx];
        if (loop.level == 0)
            return {};
        std::map<size_t, int> votes;
        for (int k = 0; k < 24; ++ k) {
            const Point p       = loop.closed.point((k + 0.5) / 24. * loop.length());
            double      nearest = 3. * spacing;
            size_t      found   = loops.size();
            for (size_t i : levels[loop.level - 1]) {
                BoundingBox bbox = loops[i].bbox;
                bbox.offset(nearest);
                if (bbox.contains(p))
                    if (const double d = loops[i].closed.distance(p.cast<double>()); d < nearest) {
                        nearest = d;
                        found   = i;
                    }
            }
            if (found < loops.size())
                ++ votes[found];
        }
        if (votes.empty())
            return {};
        return std::max_element(votes.begin(), votes.end(), [](const auto &l, const auto &r) { return l.second < r.second; })->first;
    };
    std::vector<Row>  rows;
    std::vector<char> used(loops.size(), false);
    for (size_t level = levels.size(); level -- > 0;)
        for (size_t innermost : levels[level])
            if (! used[innermost]) {
                Row row;
                for (std::optional<size_t> i = innermost; i && ! used[*i]; i = outer(*i)) {
                    used[*i] = true;
                    row.emplace_back(*i);
                }
                rows.emplace_back(std::move(row));
            }
    return rows;
}

// Where the lines change from one loop to the one after the next: at a corner or along a bend of the first of the loops.
struct Crease {
    // Position on the loop.
    double at;
    // Direction of the turn along the loop, 1 to the left.
    int    bend;
    // The lines change over between these directions, multiplied by bend: from < to.
    double from;
    double to;
    // The part of the loop between these directions, distances from the position.
    double begin;
    double end;
    bool   sharp;

    // Seen in the other direction.
    Crease reversed() const { return { at, - bend, M_PI - to, M_PI - from, - end, - begin, sharp }; }
};

std::vector<Crease> find_creases(const Loop &loop, const double spacing)
{
    const double length = loop.length();
    struct Start { double at; double turn; bool sharp; };
    std::vector<Start> starts;
    auto add_starts = [&](const double reach, const double turn_min, const double distance, const size_t count_max, const bool sharp) {
        std::vector<Start> found;
        for (size_t i = 0; i + 1 < loop.closed.points.size(); ++ i)
            if (const Start s { loop.closed.at[i], loop.turn(loop.closed.at[i], reach), sharp }; std::abs(s.turn) > turn_min)
                found.emplace_back(s);
        std::stable_sort(found.begin(), found.end(), [](const Start &l, const Start &r) { return std::abs(l.turn) > std::abs(r.turn) + 0.02; });
        size_t count = 0;
        for (const Start &s : found)
            if (count < count_max && std::none_of(starts.begin(), starts.end(), [&](const Start &o) { return o.sharp == sharp && std::abs(loop.distance_along(o.at, s.at)) < distance; })) {
                starts.emplace_back(s);
                ++ count;
            }
    };
    const double reach = std::min(2. * spacing, 0.1 * length);
    add_starts(reach, 0.3, 2. * reach, 12, true);
    add_starts(std::max(reach, 0.06 * length), 0.3, 0.08 * length, 8, false);

    std::vector<Crease> out;
    for (const Start &start : starts) {
        Crease crease;
        crease.at    = start.at;
        crease.bend  = start.turn > 0. ? 1 : -1;
        crease.sharp = start.sharp;
        // Directions right before and after the corner, averaged over a line spacing.
        const double        close  = std::min(0.8 * spacing, 0.05 * length);
        const Stretch       around = stretch(loop, start.at, 0.35 * length, 0.35 * length, true);
        std::vector<double> dirs   = around.directions(crease.bend, 0.);
        const size_t        i1     = around.line_at(- close);
        const size_t        i2     = around.line_at(close);
        auto average = [&](double t0, double t1) {
            const Vec2d  v = loop.point_around(start.at + t1).cast<double>() - loop.point_around(start.at + t0).cast<double>();
            const double a = crease.bend * std::atan2(v.y(), v.x());
            return a - std::round((a - dirs[t0 < 0. ? i1 : i2]) / (2. * M_PI)) * 2. * M_PI;
        };
        crease.from = average(- 2. * close, - close);
        crease.to   = average(close, 2. * close);
        if (crease.sharp) {
            crease.end   = std::min(spacing, 0.05 * length);
            crease.begin = - crease.end;
            if (crease.to - crease.from > 0.35)
                out.emplace_back(crease);
            continue;
        }
        // The bend goes on as long as the loop keeps turning, without a longer straight part, up to 120 degrees.
        const double middle   = 0.5 * (crease.from + crease.to);
        const double straight = std::max(10. * spacing, 0.07 * length);
        double       d1 = std::min(crease.from, dirs[i1]), d2 = std::max(crease.to, dirs[i2]), since = 0.;
        for (size_t i = i1; i > 0; -- i) {
            since += std::min(- close, around.at[i + 1]) - around.at[i];
            if (since > straight || dirs[i - 1] > d1 + 0.17)
                break;
            if (dirs[i - 1] < d1 - 0.01)
                since = 0.;
            d1 = std::min(d1, dirs[i - 1]);
        }
        since = 0.;
        for (size_t i = i2; i + 1 < dirs.size(); ++ i) {
            since += around.at[i + 1] - std::max(close, around.at[i]);
            if (since > straight || dirs[i + 1] < d2 - 0.17)
                break;
            if (dirs[i + 1] > d2 + 0.01)
                since = 0.;
            d2 = std::max(d2, dirs[i + 1]);
        }
        crease.from = std::max(d1, middle - M_PI / 3.);
        crease.to   = std::min(d2, middle + M_PI / 3.);
        size_t begin = around.line_at(0.), end = begin;
        while (begin > 0 && dirs[begin] > crease.from + 0.02)
            -- begin;
        while (end + 1 < dirs.size() && dirs[end] < crease.to - 0.02)
            ++ end;
        crease.begin = std::min(0., around.at[begin + 1]);
        crease.end   = std::max(0., around.at[end]);
        if (crease.to - crease.from > 0.5 && crease.end - crease.begin > 2. * spacing)
            out.emplace_back(crease);
    }
    return out;
}

// Line changing from a loop to the one after the next along a crease. Its sides are parallel to those of the first loop.
struct Turn {
    struct Side {
        Vec2d  start;
        Vec2d  along;
        // Angle of it, continuous along the line.
        double direction;
        // How far through the bend: 0 before to 1 behind it.
        double progress;
        // Distance from the first loop towards the next ones and width of the line, in line spacings.
        double distance { 0. };
        double width { 1. };
    };
    std::vector<Side> sides;
    Vec2d             end;

    Vec2d  corner(size_t i) const { return i < sides.size() ? sides[i].start : end; }
    // The first side that far through the bend.
    size_t first_side(double progress) const
    {
        return std::find_if(sides.begin(), sides.end(), [progress](const Side &s) { return s.progress >= progress; }) - sides.begin();
    }
    // The line changes over between these corners.
    size_t bend_begin() const { return this->first_side(1e-9); }
    size_t bend_end() const { return this->first_side(1.); }
    double length(size_t begin, size_t end) const
    {
        double out = 0.;
        for (size_t i = begin; i < end; ++ i)
            out += (this->corner(i + 1) - this->corner(i)).norm();
        return out;
    }
    double bend_length() const { return this->length(this->bend_begin(), this->bend_end()); }
    // The largest part of the bend at one corner.
    double largest_step() const
    {
        double out = 0.;
        for (size_t i = 1; i < sides.size(); ++ i)
            out = std::max(out, sides[i].progress - sides[i - 1].progress);
        return out;
    }
    double length_outside(bool behind) const { return behind ? this->length(this->bend_end(), sides.size()) : this->length(0, this->bend_begin()); }
    // Point at a distance before or behind the bend.
    Vec2d  outside(double distance, bool behind) const
    {
        const size_t last = behind ? sides.size() : 0;
        for (size_t i = behind ? this->bend_end() : this->bend_begin(); i != last;) {
            const size_t next = behind ? i + 1 : i - 1;
            const Vec2d  v    = this->corner(next) - this->corner(i);
            const double l    = v.norm();
            if (distance < l)
                return this->corner(i) + v * (distance / l);
            distance -= l;
            i         = next;
        }
        return this->corner(last);
    }
    // Cut off what is further away from the bend.
    void   cut(double distance, bool behind)
    {
        const Vec2d tip = this->outside(distance, behind);
        if (behind) {
            for (size_t i = this->bend_end(); i < sides.size(); ++ i) {
                const double l = (this->corner(i + 1) - this->corner(i)).norm();
                if (distance <= l) {
                    end = tip;
                    sides.erase(sides.begin() + i + 1, sides.end());
                    break;
                }
                distance -= l;
            }
        } else {
            for (size_t i = this->bend_begin(); i > 0; -- i) {
                const double l = (this->corner(i) - this->corner(i - 1)).norm();
                if (distance <= l) {
                    sides[i - 1].start = tip;
                    sides.erase(sides.begin(), sides.begin() + i - 1);
                    break;
                }
                distance -= l;
            }
        }
    }
    // The line from a distance before to a distance behind the bend.
    WideLine line(double before, double behind) const
    {
        Turn part = *this;
        part.cut(before, false);
        part.cut(behind, true);
        WideLine out;
        for (const Side &side : part.sides)
            out.add(side.start.cast<coord_t>(), side.width);
        out.add(part.end.cast<coord_t>(), 1.);
        return out;
    }
};

// Spiral made of some loops of a row.
struct Spiral {
    size_t   used { 0 };
    // From the line going in to the one coming back out.
    WideLine line;
    // Taken out of the parent.
    double   begin { 0. };
    double   end { 0. };
};

// Line printed in one go, with others inserted into it.
struct Part {
    SearchPath         path;
    BoundingBox        bbox;
    struct Child { double begin; double end; size_t part; };
    std::vector<Child> children;

    explicit Part(WideLine &&line) : path(Path(std::move(line))), bbox(path.points) {}
    bool is_free(double begin, double end) const
    {
        return std::none_of(children.begin(), children.end(), [&](const Child &c) { return begin < c.end + 1. && end > c.begin - 1.; });
    }
};

// Winds two lines through the loops of a row: one goes in over every second loop, the other one comes back out over the loops
// between them. At the crease each line changes from its loop to the one after the next. All these lines are made from the first loop,
// each side moved in parallel, by two lines more behind the crease than before it. So they stay next to each other.
//
// Along a bend the lines leave the first loops slowly. The space opening up there is filled by making the first two lines wider, up
// to where it takes two more lines: the ends of the spiral. The same the other way around at the last loops.
class SpiralBuilder
{
public:
    SpiralBuilder(const std::vector<Loop> &loops, const Row &row, const Crease &crease, bool forward, double spacing) :
        m_loops(loops), m_row(row), m_crease(forward ? crease : crease.reversed()), m_forward(forward), m_s(spacing)
    {
        m_deeper = loops[row[1]].level > loops[row[0]].level;
        m_side   = m_deeper == forward ? 1 : -1;
        m_convex = m_crease.bend * m_side > 0;
        const double turn = std::clamp(m_crease.to - m_crease.from, 0.35, 2.8);
        m_reach  = (m_crease.sharp ? 2. * (1. + std::abs(std::cos(turn))) / std::sin(turn) : 2. / turn + 2. * std::tan(0.5 * std::min(turn, 2.1))) * m_s;
        m_margin = m_reach + (std::tan(0.5 * turn) + 1.5) * m_s;
    }

    // A spiral with more than a number of loops.
    std::optional<Spiral> build(const Part *parent, const size_t more_than)
    {
        const double s = m_s;
        if (parent) {
            // Is the parent next to the first loop before and behind the crease?
            const double beside = (std::tan(0.5 * std::clamp(m_crease.to - m_crease.from, 0.35, 2.6)) + 0.5) * s;
            for (double t : { m_crease.begin - beside, m_crease.end + beside })
                if (parent->path.distance(this->loop(0).point_around(m_crease.at + (m_forward ? t : - t)).cast<double>()) > 1.5 * s)
                    return {};
        }
        if (! this->make_turns(parent))
            return {};
        // This takes longest, so only where there may be enough loops.
        for (size_t i = 0; i < m_turns.size() && m_turns.size() >= more_than; ++ i)
            if (! this->is_between(m_turns[i].turn, int(i) - 1))
                m_turns.erase(m_turns.begin() + i, m_turns.end());
        if (m_turns.empty() || m_turns.size() < more_than)
            return {};
        // The first line changing over: from the parent, else from the first loop.
        const int    first      = parent ? -1 : 0;
        const bool   wide_start = this->is_wide(m_base);
        const size_t n_min      = parent ? 3 : 4;
        size_t       n          = m_turns.size() + 1;
        if (wide_start && n < n_min)
            return {};
        // With the space opening up filled.
        auto wider = [&](int j, bool wide_end) {
            return this->make_step(j, [=](double w) -> Place {
                if (wide_start && w < Start && j == first)
                    return { j + 0.5 * w, 1. + w };
                if (wide_start && w < Start && j == first + 1)
                    return { j + 1.5 * w, 1. + w };
                if (wide_end && w > End && j == int(n) - 3)
                    return { j + 2. - 0.5 * (1. - w), 2. - w };
                if (wide_end && w > End && j == int(n) - 4)
                    return { j + 2. - 1.5 * (1. - w), 2. - w };
                return { j + 2. * w, 1. };
            }, parent, false);
        };

        // Starts of both lines: 0 comes back out on the first loop, 1 goes in on the second one.
        Spiral   out;
        WideLine starts[2];
        double   entries_start[2] = { 0., 0. };
        Vec2d    back;
        for (int k : { 0, 1 }) {
            if (k == 1 && parent && ! wide_start)
                break;
            std::optional<Turn> turn;
            if (wide_start) {
                // Two lines side by side, as soon as there is space for them.
                turn = this->moved(m_base, [=](double w) -> Place {
                    const double v = std::max(w, 0.35);
                    return { first + k - (0.5 + k) * (1. - v), v };
                }, 0.1, 1.);
                const std::optional<Step> neighbor = wider(first, false);
                if (! turn || ! neighbor || ! this->trim(*turn, *neighbor, true))
                    return {};
            } else {
                // The first lines behind the corner start at the last ones before it.
                const double edge = first - (m_convex ? 0. : 1.);
                turn = this->moved(m_base, [=](double w) -> Place { return { w < 0.5 ? edge : double(k), 1. }; });
                if (! turn)
                    return {};
                const size_t corner = turn->first_side(0.5);
                const Vec2d  wall   = turn->sides[corner - 1].along;
                turn->sides.erase(turn->sides.begin(), turn->sides.begin() + corner);
                if (! parent) {
                    // Slanted ends leave a triangle open, fill it with a short piece along the wall.
                    const Turn::Side side  = turn->sides.front();
                    const double     angle = std::abs(angle_between(wall, side.along));
                    // The first line is at the wall, half of the piece would be on it.
                    const double     more  = (k == 0 ? 0.5 : 1.) * std::min(0.5 / std::tan(std::max(std::min(angle, M_PI - angle), 0.4)), 1.) * s;
                    if (more > 0.1 * s) {
                        const Vec2d along = angle > 0.5 * M_PI ? Vec2d(- wall) : wall;
                        turn->sides.insert(turn->sides.begin(), { side.start - along * more, along, side.direction, 1., side.distance });
                    }
                }
            }
            double behind = s;
            if (const int j = wide_start ? first + k : k; j >= 0) {
                const auto on = this->on_line(*turn, true, this->loop(j).closed);
                if (! on)
                    return {};
                behind           = on->first;
                entries_start[j] = this->position(j, turn->outside(behind, true), true);
            }
            if (k == 0)
                back = wide_start ? turn->outside(behind, true) : turn->sides.front().start;
            starts[k] = turn->line(0., behind);
            // The side of the outline before the corner may be too short for it. Thin lines are closer to the outline than the loop.
            if (! parent && (m_deeper ? 1. : -1.) * this->loop(0).depth(starts[k].points.front().cast<double>()) < - (0.25 + 0.5 * (1. - starts[k].widths.front())) * s)
                return {};
        }
        if (parent) {
            const Step &leaving = m_turns.front();
            if (! this->fits(*parent, leaving.turn.outside(leaving.before, false), back, out))
                return {};
            if (wide_start) {
                // The line coming back ends at the parent, the other one is where the first loop begins.
                starts[0].reverse();
                starts[0].widths.back() = starts[1].widths.front();
                starts[0].add(starts[1]);
            }
        }

        // In the middle both lines are connected: side by side in a bend, or at the last line behind a corner.
        std::vector<Step>   steps;
        WideLine            ends[2];
        std::vector<double> entries, exits;
        for (;; -- n) {
            if (n < (wide_start ? n_min : 2) || n <= more_than)
                return {};
            const Turn &last     = m_turns[n - 2].turn;
            const bool  wide_end = this->is_wide(last);
            if (wide_end && n < n_min)
                return {};
            // Where sides of the loops have vanished, the crease may have turned to the other side.
            const bool  convex   = m_side * (last.sides[last.bend_end()].direction - last.sides[last.bend_begin() - 1].direction) > 0.;
            bool ok = true;
            steps.clear();
            for (int j = first; ok && j + 2 < int(n); ++ j)
                if ((wide_start && j <= first + 1) || (wide_end && j >= int(n) - 4)) {
                    std::optional<Step> step = wider(j, wide_end);
                    if (step)
                        steps.emplace_back(std::move(*step));
                    else
                        ok = false;
                } else
                    steps.emplace_back(m_turns[j + 1]);
            if (! ok)
                continue;
            entries.assign(n, 0.);
            exits.assign(n, 0.);
            entries[0] = entries_start[0];
            entries[1] = entries_start[1];
            for (size_t i = 0; i < steps.size(); ++ i) {
                const int j = int(i) + first;
                if (j >= 0)
                    exits[j] = this->position(j, steps[i].turn.outside(steps[i].before, false), false);
                entries[j + 2] = this->position(j + 2, steps[i].turn.outside(steps[i].behind, true), true);
            }
            Vec2d tips[2];
            for (int k = 0; ok && k < 2; ++ k) {
                const int           j = int(n) - 2 + k;
                std::optional<Turn> turn;
                if (wide_end) {
                    turn = this->moved(last, [=](double w) -> Place {
                        const double v = std::min(w, 0.65);
                        return { j + (1.5 - k) * v, 1. - v };
                    }, 0., 0.9);
                    if (turn && ! this->trim(*turn, steps.back(), false))
                        turn.reset();
                } else if ((turn = this->moved(last, [=](double w) -> Place { return { w < 0.5 ? double(j) : double(n) - (convex ? 0. : 1.), 1. }; }))) {
                    const size_t corner = turn->first_side(0.5);
                    turn->end = turn->corner(corner);
                    turn->sides.erase(turn->sides.begin() + corner, turn->sides.end());
                }
                // Behind a corner to the other side the first line goes on a bit further than its loop.
                const auto on = turn ? this->on_line(*turn, false, this->loop(j).closed) : std::nullopt;
                if (! on || on->first > (wide_end || convex || k == 1 ? 1.3 * s : m_reach + s)) {
                    ok = false;
                    break;
                }
                exits[j] = this->position(j, turn->outside(on->first, false), false);
                ends[k]  = turn->line(on->first, 0.);
                tips[k]  = turn->end;
            }
            for (size_t j = 0; ok && j < n; ++ j)
                ok = entries[j] + exits[j] < this->loop(j).length() - 0.4 * s;
            if (! ok || (tips[0] - tips[1]).norm() > (wide_end ? 8. : 3.) * s)
                continue;
            // Is there space for both ends, also where the loops are getting narrow?
            WideLine link = ends[0];
            link.widths.back() = ends[1].widths[ends[1].widths.size() - 2];
            link.add(ends[1].points.back(), 1.);
            ok = this->is_free(ends[1], ends[0]);
            for (size_t i = std::max<size_t>(steps.size(), 2) - 2; ok && i < steps.size(); ++ i) {
                const WideLine neighbor = steps[i].turn.line(steps[i].before, steps[i].behind);
                ok = this->is_free(link, neighbor) && this->is_free(ends[1], neighbor);
            }
            if (ok)
                break;
        }
        if (parent)
            starts[1] = steps.front().turn.line(steps.front().before, steps.front().behind);

        WideLine arms[2];
        for (size_t arm : { 0, 1 }) {
            WideLine &line = arms[arm];
            line.add(starts[arm]);
            for (size_t j = arm; j < n; j += 2) {
                for (const Vec2d &p : stretch(this->loop(j), m_at[j], - entries[j], this->loop(j).length() - exits[j], m_forward).points)
                    line.add(p.cast<coord_t>(), 1.);
                if (j + 2 < n) {
                    const Step &step = steps[int(j) - first];
                    line.add(step.turn.line(step.before, step.behind));
                } else
                    line.add(ends[j + 2 - n]);
            }
        }
        arms[0].reverse();
        out.line = std::move(arms[1]);
        out.line.widths.back() = arms[0].widths.front();
        out.line.add(arms[0]);
        out.used = n;
        return out;
    }

private:
    // Where a line runs at some progress through the bend: distance from the first loop towards the next ones and width, in line spacings.
    struct Place { double distance; double width; };
    // A line changing over and how far from the bend it is on the loops before and behind it.
    struct Step { Turn turn; double before { 0. }; double behind { 0. }; };
    // Progress of the bend where the ends of the spiral are.
    static constexpr double Start = 0.45;
    static constexpr double End   = 0.55;

    const Loop& loop(size_t j) const { return m_loops[m_row[j]]; }
    // Does the line turn gradually? The bend may have shrunk to a corner.
    bool        is_wide(const Turn &turn) const { return turn.bend_length() > 2. * m_s && turn.largest_step() < 0.6; }
    // Distance of a point on a loop behind (before) the crease.
    double      position(size_t j, const Vec2d &p, bool behind) const
    {
        const Loop  &loop      = this->loop(j);
        const double d         = loop.closed.nearest(p).second - m_at[j];
        const double tolerance = 0.1 * loop.length();
        return loop.wrapped((m_forward == behind ? d : - d) + tolerance) - tolerance;
    }

    // The lines changing over, as far as they get from each loop to the one after the next. The first one starts a line before the first loop.
    bool make_turns(const Part *parent)
    {
        const Loop   &loop   = this->loop(0);
        const double  margin = std::min(m_margin, 0.5 * (loop.length() - (m_crease.end - m_crease.begin) - m_s));
        if (margin < m_s)
            return false;
        const Stretch             around = stretch(loop, m_crease.at, margin - m_crease.begin, margin + m_crease.end, m_forward);
        const std::vector<double> dirs   = around.directions(m_crease.bend, 0.5 * (m_crease.from + m_crease.to));
        double                    progress = 0.;
        for (size_t i = 0; i < dirs.size(); ++ i) {
            double w = around.at[i + 1] <= m_crease.begin + 1. ? 0. : around.at[i] >= m_crease.end - 1. ? 1. :
                std::clamp((dirs[i] - m_crease.from) / (m_crease.to - m_crease.from), 0., 1.);
            if (m_crease.sharp)
                w = w < 0.5 ? 0. : 1.;
            progress = std::max(progress, w);
            m_base.sides.push_back({ around.points[i], (around.points[i + 1] - around.points[i]).normalized(), m_crease.bend * dirs[i], progress });
        }
        m_base.end = around.points.back();
        // Corners have their own creases.
        if (! m_crease.sharp && ! this->is_wide(m_base))
            return false;
        m_at.emplace_back(m_crease.at);
        for (int j = -1; j + 2 < int(m_row.size()); ++ j) {
            std::optional<Step> step = this->make_step(j, [j](double w) -> Place { return { j + 2. * w, 1. }; }, parent, true);
            if (! step || ! this->is_hidden(step->turn))
                break;
            m_at.emplace_back(this->loop(j + 2).closed.nearest(step->turn.corner(step->turn.first_side(0.5))).second);
            m_turns.emplace_back(std::move(*step));
        }
        return ! m_turns.empty();
    }

    // Line changing over from a loop (-1: the parent) to the one after the next, made from the one before it.
    template<typename Fn> std::optional<Step> make_step(const int j, const Fn &place, const Part *parent, const bool extended) const
    {
        std::optional<Turn> turn = this->moved(j < 1 ? m_base : m_turns[j].turn, place);
        if (! turn)
            return {};
        Step out;
        for (bool behind : { false, true }) {
            const int target = behind ? j + 2 : j;
            if (target < 0 && ! parent)
                continue;
            const auto on = this->on_line(*turn, behind, target < 0 ? parent->path : this->loop(target).closed);
            if (! on || on->first > m_reach + 1.5 * m_s)
                return {};
            (behind ? out.behind : out.before) = on->first;
            if (extended && target >= 0)
                this->extend(*turn, this->loop(target), *on, behind);
        }
        out.turn = std::move(*turn);
        return out;
    }

    // Line with its sides parallel to those of another one, at the place depending on their progress. Only the sides with a progress from
    // min to max. Empty if there is nothing left of the line before or behind the bend.
    template<typename Fn> std::optional<Turn> moved(const Turn &from, const Fn &place, const double min = 0., const double max = 1.) const
    {
        Turn out;
        for (size_t i = 0; i < from.sides.size(); ++ i) {
            Turn::Side side = from.sides[i];
            if (side.progress < min)
                continue;
            if (side.progress > max)
                break;
            const Place at    = place(side.progress);
            const Vec2d aside = Vec2d(- side.along.y(), side.along.x()) * (m_side * m_s * (at.distance - side.distance));
            side.start   += aside;
            side.distance = at.distance;
            side.width    = at.width;
            out.end       = from.corner(i + 1) + aside;
            bool goes_on  = false;
            while (! out.sides.empty()) {
                const Turn::Side last = out.sides.back();
                // Lines turning around further don't meet.
                if (std::abs(side.direction - last.direction) > M_PI - 0.03)
                    return {};
                const double sine    = cross2(last.along, side.along);
                const Vec2d  between = side.start - last.start;
                if (std::abs(sine) > 1e-3) {
                    if (const double t = cross2(between, side.along) / sine; t >= 0.) {
                        side.start = last.start + last.along * t;
                        break;
                    }
                } else if (const double t = last.along.dot(between); t >= 0.) {
                    if (const double step = cross2(last.along, between); std::abs(step) > 0.02 * m_s) {
                        const double turn = step > 0. ? 1. : -1.;
                        out.sides.push_back({ last.start + last.along * t, Vec2d(- last.along.y(), last.along.x()) * turn, last.direction + turn * 0.5 * M_PI, side.progress, side.distance, side.width });
                    } else
                        goes_on = side.progress == last.progress;
                    break;
                }
                // Nothing left of the last side.
                out.sides.pop_back();
                if (out.sides.empty() && min <= 0. && side.progress > 0.)
                    return {};
            }
            if (! goes_on)
                out.sides.emplace_back(side);
        }
        while (! out.sides.empty()) {
            const Turn::Side &last = out.sides.back();
            const double      t    = (out.end - last.start).dot(last.along);
            if (t > 0.) {
                out.end = last.start + last.along * t;
                break;
            }
            out.sides.pop_back();
        }
        if (out.sides.empty() || (min <= 0. && out.sides.front().progress > 0.) || (max >= 1. && out.sides.back().progress < 1.))
            return {};
        return out;
    }

    // Between which distances before or behind the bend is it on a loop or a part?
    std::optional<std::pair<double, double>> on_line(const Turn &turn, const bool behind, const SearchPath &target) const
    {
        const double          length = turn.length_outside(behind);
        std::optional<double> nearest;
        double                farthest = 0.;
        bool                  last     = false;
        for (double t = 0.; t <= length; t += (nearest ? 1.2 : 0.4) * m_s) {
            const bool on = target.distance(turn.outside(t, behind)) < 0.1 * m_s;
            if (on && last) {
                // Not right at a corner.
                if (! nearest)
                    nearest = t;
                farthest = t;
            } else if (nearest)
                break;
            last = on;
        }
        return nearest ? std::make_optional(std::make_pair(*nearest, farthest)) : std::nullopt;
    }

    // Let the line go on along the loop it is on, as far as it takes to make the next one from it.
    void extend(Turn &turn, const Loop &loop, const std::pair<double, double> &on, const bool behind) const
    {
        const double wanted = on.first + std::min(m_margin, std::max(0.4 * loop.length(), on.second - on.first));
        turn.cut(std::min(wanted, on.second), behind);
        if (wanted <= on.second)
            return;
        const Vec2d   tip   = behind ? turn.end : turn.sides.front().start;
        const double  more  = wanted - on.second;
        const Stretch along = stretch(loop, loop.closed.nearest(tip).second, behind ? 0. : more, behind ? more : 0., m_forward);
        const size_t  n     = along.points.size() - 1;
        if (behind) {
            for (size_t i = 0; i < n; ++ i) {
                const Turn::Side last  = turn.sides.back();
                const Vec2d      v     = (along.points[i + 1] - along.points[i]).normalized();
                const double     angle = angle_between(last.along, v);
                if (i > 0 || std::abs(angle) > 1e-3)
                    turn.sides.push_back({ along.points[i], v, last.direction + angle, 1., last.distance });
            }
            turn.end = along.points.back();
        } else {
            std::vector<Turn::Side> added;
            for (size_t i = n; i > 0; -- i) {
                const Turn::Side next  = added.empty() ? turn.sides.front() : added.back();
                const Vec2d      v     = (along.points[i] - along.points[i - 1]).normalized();
                const double     angle = angle_between(v, next.along);
                if (i < n || std::abs(angle) > 1e-3)
                    added.push_back({ along.points[i - 1], v, next.direction - angle, 0., next.distance });
                else
                    turn.sides.front().start = along.points[i - 1];
            }
            turn.sides.insert(turn.sides.begin(), added.rbegin(), added.rend());
        }
    }

    // Does a line change over where it turns? Else there would be a step.
    bool is_hidden(const Turn &turn) const
    {
        for (size_t i = turn.bend_begin(); i <= turn.bend_end(); ++ i) {
            const Turn::Side &side = turn.sides[i], &last = turn.sides[i - 1];
            if (std::abs(side.distance - last.distance) > 0.02 + 8. * std::sin(std::min(std::abs(side.direction - last.direction), 0.5 * M_PI)))
                return false;
        }
        return true;
    }

    // Does a line changing over run between both loops as expected? Otherwise there may be other loops in the way.
    bool is_between(const Turn &turn, const int j) const
    {
        const size_t begin = turn.bend_begin(), end = turn.bend_end();
        double       angle = 0.;
        for (size_t i = begin; i <= end; ++ i)
            angle = std::max(angle, std::abs(turn.sides[i].direction - turn.sides[i - 1].direction));
        // Corners are further away from each other than the lines.
        const double corner = 1. / std::cos(0.5 * std::min(angle, 2.8));
        auto         beyond = [this](size_t j, const Vec2d &p) { return (m_deeper ? 1. : -1.) * this->loop(j).depth(p) / m_s; };
        // Exactly only towards the next loops, there are others beyond them.
        auto         fits   = [&](const Vec2d &p, double w1, double w2) {
            const double left = - beyond(j + 2, p);
            if (left < 2. * (1. - w2) - 0.2 || left > corner * 2. * (1. - w1) + 0.7)
                return false;
            const double done = j < 0 ? 2. * w1 : beyond(j, p);
            return done > 2. * w1 - 0.7 && done < corner * 2. * w2 + 0.7;
        };
        // No more points than needed, on each of them it takes to search both loops.
        double since = std::numeric_limits<double>::max();
        for (size_t i = begin; i <= end; ++ i) {
            const Turn::Side &side = turn.sides[i], &last = turn.sides[i - 1];
            if (since > 2. * m_s || i == end || std::abs(side.direction - last.direction) > 0.2) {
                if (! fits(side.start, last.progress, side.progress))
                    return false;
                since = 0.;
            }
            if (i < end) {
                const Vec2d v     = turn.corner(i + 1) - side.start;
                const int   parts = int(v.norm() / (3. * m_s)) + 1;
                for (int k = 1; k < parts; ++ k)
                    if (! fits(side.start + v * (double(k) / parts), side.progress, side.progress))
                        return false;
                since += v.norm() / parts;
            }
        }
        return true;
    }

    // Cut off a line starting (or ending) within the bend where it gets onto the line next to it.
    bool trim(Turn &turn, const Step &neighbor, const bool at_start) const
    {
        Turn next = neighbor.turn;
        next.cut(neighbor.before, false);
        next.cut(neighbor.behind, true);
        // Space to the edge of the neighbor.
        auto space = [&](const Vec2d &p, double width) {
            double out = std::numeric_limits<double>::max();
            for (size_t i = 0; i < next.sides.size(); ++ i) {
                const Turn::Side &side = next.sides[i];
                const double      t    = std::clamp((p - side.start).dot(side.along), 0., (next.corner(i + 1) - side.start).norm());
                out = std::min(out, (side.start + side.along * t - p).norm() - 0.5 * (width + side.width) * m_s);
            }
            return out;
        };
        // From where it is a whole line.
        const size_t from = at_start ? turn.bend_end() : turn.bend_begin();
        const size_t to   = at_start ? 0 : turn.sides.size();
        Vec2d        last = turn.corner(from);
        for (size_t i = from; i != to;) {
            const size_t next_i = at_start ? i - 1 : i + 1;
            const size_t side   = std::min(i, next_i);
            const Vec2d  a      = turn.corner(i), b = turn.corner(next_i);
            const int    steps  = std::max(1, int(std::ceil((b - a).norm() / (0.2 * m_s))));
            for (int step = 0; step <= steps; ++ step) {
                const Vec2d p = a + (b - a) * (double(step) / steps);
                if (space(p, turn.sides[side].width) < - 0.25 * m_s) {
                    if (i == from && step == 0)
                        return false;
                    if (at_start) {
                        turn.sides[side].start = last;
                        turn.sides.erase(turn.sides.begin(), turn.sides.begin() + side);
                    } else {
                        turn.end = last;
                        turn.sides.erase(turn.sides.begin() + side + 1, turn.sides.end());
                    }
                    return true;
                }
                last = p;
            }
            i = next_i;
        }
        return true;
    }

    // Doesn't the line get onto another one?
    bool is_free(const WideLine &line, const WideLine &other) const
    {
        for (size_t i = 0; i + 1 < line.points.size(); ++ i) {
            const Vec2d a     = line.points[i].cast<double>();
            const Vec2d v     = (line.points[i + 1] - line.points[i]).cast<double>();
            const int   parts = int(v.norm() / (0.5 * m_s)) + 1;
            for (int k = 0; k <= parts; ++ k) {
                const Vec2d p = a + v * (double(k) / parts);
                for (size_t j = 0; j + 1 < other.points.size(); ++ j) {
                    const Vec2d  b = other.points[j].cast<double>();
                    const Vec2d  w = (other.points[j + 1] - other.points[j]).cast<double>();
                    const double t = std::clamp((p - b).dot(w) / std::max(1., w.squaredNorm()), 0., 1.);
                    if ((b + w * t - p).norm() < (0.5 * (line.widths[i] + other.widths[j]) - 0.4) * m_s)
                        return false;
                }
            }
        }
        return true;
    }

    // The parent has to run next to the first loop along the bend, there the spiral is inserted.
    bool fits(const Part &parent, const Vec2d &leaving, const Vec2d &returning, Spiral &out) const
    {
        const std::optional<Turn> expected = this->moved(m_base, [](double) -> Place { return { -1., 1. }; });
        if (! expected)
            return false;
        Points points;
        for (const Turn::Side &side : expected->sides)
            points.emplace_back(side.start.cast<coord_t>());
        points.emplace_back(expected->end.cast<coord_t>());
        const Path along(std::move(points));
        auto       position = [&along](const Vec2d &p) {
            double out = 0., best = std::numeric_limits<double>::max();
            for (size_t i = 0; i + 1 < along.points.size(); ++ i) {
                const Vec2d  a = along.points[i].cast<double>();
                const Vec2d  v = (along.points[i + 1] - along.points[i]).cast<double>();
                const double t = std::clamp((p - a).dot(v) / std::max(1., v.squaredNorm()), 0., 1.);
                if (const double d = (a + v * t - p).norm(); d < best) {
                    best = d;
                    out  = along.at[i] + t * v.norm();
                }
            }
            return out;
        };
        const double t0 = position(leaving), t1 = position(returning);
        out.begin = parent.path.nearest(leaving).second;
        out.end   = parent.path.nearest(returning).second;
        const double sign = out.end < out.begin ? -1. : 1.;
        if (t1 <= t0 || std::abs(out.begin + sign * (t1 - t0) - out.end) > m_s || ! parent.is_free(std::min(out.begin, out.end), std::max(out.begin, out.end)))
            return false;
        const int n = int((t1 - t0) / (2. * m_s)) + 2;
        for (int i = 0; i <= n; ++ i) {
            const double t = (t1 - t0) * i / n;
            const auto [distance, at] = parent.path.nearest(along.point(t0 + t).cast<double>());
            if (distance > 0.15 * m_s || std::abs(out.begin + sign * t - at) > m_s)
                return false;
        }
        return true;
    }

    const std::vector<Loop> &m_loops;
    const Row               &m_row;
    const Crease             m_crease;
    const bool               m_forward;
    const double             m_s;
    // Do the loops get deeper along the row? Side of the next ones, 1 left, and whether the crease turns there.
    bool                     m_deeper;
    int                      m_side;
    bool                     m_convex;
    // How far a line changing over may be off the loops before and behind the bend, and the length needed to make the next one from it.
    double                   m_reach;
    double                   m_margin;
    // The first loop, the lines changing over (the one from loop j is the j + 1st) and the crease on each loop.
    Turn                     m_base;
    std::vector<Step>        m_turns;
    std::vector<double>      m_at;
};

// A single loop, cut open next to the parent: joined by two lines a line spacing apart.
std::optional<Spiral> open_loop(const Loop &loop, const Part &parent, const double spacing)
{
    BoundingBox near_loop = loop.bbox;
    near_loop.offset(1.5 * spacing);
    const double length = loop.length();
    if (! near_loop.overlap(parent.bbox) || length < 1.6 * spacing)
        return {};
    // At corners of 90 degrees one of the lines goes on straight and doesn't show.
    std::vector<std::pair<double, double>> places;
    const double reach = std::min(2. * spacing, 0.1 * length);
    for (size_t i = 0; i + 1 < loop.closed.points.size(); ++ i)
        if (const double off = std::abs(std::abs(loop.turn(loop.closed.at[i], reach)) - 0.5 * M_PI); off < 0.6) {
            places.emplace_back(off, loop.closed.at[i]);
            places.emplace_back(off, loop.closed.at[i] - spacing);
        }
    std::stable_sort(places.begin(), places.end(), [](const auto &l, const auto &r) { return l.first < r.first; });
    if (places.size() > 40)
        places.resize(40);
    for (double t = 0.; t < length; t += 0.5 * spacing)
        places.emplace_back(0., t);
    // At first at straight parallel sides, then also at tiny or sharp loops.
    for (const auto &[distance_min, distance_max, width_min, width_max] : { std::make_tuple(0.85, 1.15, 0.85, 1.2), std::make_tuple(0.5, 1.5, 0.3, 1.6) })
        for (const auto &[off, t0] : places) {
            const double t1  = t0 + spacing;
            const Vec2d  p0  = loop.point_around(t0).cast<double>();
            const Vec2d  p1  = loop.point_around(t1).cast<double>();
            if ((p1 - p0).norm() < 0.8 * spacing)
                continue;
            const auto [d0, a0] = parent.path.nearest(p0);
            if (d0 < distance_min * spacing || d0 > distance_max * spacing)
                continue;
            const auto [d1, a1] = parent.path.nearest(p1);
            const double dm     = parent.path.distance(loop.point_around(0.5 * (t0 + t1)).cast<double>());
            if (d1 < distance_min * spacing || d1 > distance_max * spacing || dm < distance_min * spacing || dm > distance_max * spacing ||
                std::abs(a1 - a0) < width_min * spacing || std::abs(a1 - a0) > width_max * spacing || ! parent.is_free(std::min(a0, a1), std::max(a0, a1)))
                continue;
            Spiral out;
            out.used = 1;
            for (const Vec2d &p : stretch(loop, t1, 0., length - spacing, true).points)
                out.line.add(p.cast<coord_t>(), 1.);
            out.begin = a1;
            out.end   = a0;
            return out;
        }
    return {};
}

// Where a line gets onto a loop it may be slightly beside it. Spread such steps over a longer part of the line.
void smooth_steps(WideLine &line, const double spacing)
{
    for (size_t i = 1; i + 2 < line.points.size(); ++ i) {
        const Vec2d before = (line.points[i] - line.points[i - 1]).cast<double>();
        const Vec2d step   = (line.points[i + 1] - line.points[i]).cast<double>();
        const Vec2d behind = (line.points[i + 2] - line.points[i + 1]).cast<double>();
        if (step.norm() < 0.15 * spacing && std::abs(angle_between(before, step)) > 0.35 && std::abs(angle_between(before, behind)) < 0.35) {
            line.points[i]     -= (before * std::min(0.5, 0.5 * spacing / before.norm())).cast<coord_t>();
            line.points[i + 1] += (behind * std::min(0.5, 0.5 * spacing / behind.norm())).cast<coord_t>();
        }
    }
}

// Is there a place where two loops run next to each other?
bool are_neighbors(const Loop &l1, const Loop &l2, const double spacing)
{
    const double distance = 1.5 * spacing;
    BoundingBox  bbox     = l1.bbox;
    bbox.offset(distance);
    if (! bbox.overlap(l2.bbox))
        return false;
    // Along the shorter one in steps as large as the distance allows. It may be next to the other one only at a narrow neck.
    const Loop &along = l1.length() < l2.length() ? l1 : l2;
    const Loop &other = l1.length() < l2.length() ? l2 : l1;
    for (double t = 0.; t < along.length();) {
        const double left = other.closed.distance(along.closed.point(t).cast<double>()) - distance;
        if (left < 0.)
            return true;
        t += std::max(spacing, left);
    }
    return false;
}

// Join as many of the loops as possible, starting from the outer ones.
std::vector<WideLine> connect_loops(const std::vector<Loop> &loops, const double spacing, const double clip_end)
{
    std::vector<WideLine> out;
    std::vector<Row>      rows = make_rows(loops, spacing);
    std::vector<Part>     parts;
    // The part each loop is in.
    const size_t          none = std::numeric_limits<size_t>::max();
    std::vector<size_t>   part_of(loops.size(), none);
    // Loops are sorted by their level. Those further apart than one level are not next to each other.
    std::vector<std::vector<size_t>> neighbors(loops.size());
    for (size_t i = 0; i < loops.size(); ++ i)
        for (size_t j = i + 1; j < loops.size() && loops[j].level <= loops[i].level + 1; ++ j)
            if (are_neighbors(loops[i], loops[j], spacing)) {
                neighbors[i].emplace_back(j);
                neighbors[j].emplace_back(i);
            }

    // The best spiral through the first loops of a row.
    auto make_spiral = [&](const Row &row, const Part *parent) {
        std::optional<Spiral> best;
        auto length = [&](size_t begin) {
            return std::accumulate(row.begin() + begin, row.end(), 0., [&](double sum, size_t i) { return sum + loops[i].length(); });
        };
        // A tiny rest left in the middle doesn't matter.
        const double rest_max = std::max(5. * spacing, 0.01 * length(0));
        if (row.size() > 1)
            for (const Crease &crease : find_creases(loops[row.front()], spacing))
                for (bool forward : { true, false }) {
                    if (std::optional<Spiral> spiral = SpiralBuilder(loops, row, crease, forward, spacing).build(parent, best ? best->used : 0); spiral)
                        best = std::move(spiral);
                    if (best && (best->used == row.size() || (best->used > 2 && length(best->used) < rest_max)))
                        return best;
                }
        return best;
    };
    // Add a part made of the first loops of a row, rest: what else there is of the row it was taken from.
    auto add_part = [&](Spiral &&spiral, const Row &row, Row &&rest, std::optional<size_t> parent) {
        if (parent) {
            if (spiral.begin > spiral.end) {
                std::swap(spiral.begin, spiral.end);
                spiral.line.reverse();
            }
            parts[*parent].children.push_back({ spiral.begin, spiral.end, parts.size() });
        }
        for (size_t i = 0; i < spiral.used; ++ i)
            part_of[row[i]] = parts.size();
        parts.emplace_back(std::move(spiral.line));
        // Rows are sorted from the middle outwards.
        if (spiral.used < row.size()) {
            Row left(row.begin() + spiral.used, row.end());
            if (loops[left.front()].level < loops[left.back()].level)
                std::reverse(left.begin(), left.end());
            rows.emplace_back(std::move(left));
        }
        if (! rest.empty())
            rows.emplace_back(std::move(rest));
    };
    // Loop of a row next to a part, to start from: its ends, else one in between.
    auto entry = [&](const Row &row, size_t part) -> std::optional<size_t> {
        auto is_next = [&](size_t i) {
            return std::any_of(neighbors[row[i]].begin(), neighbors[row[i]].end(), [&](size_t loop) { return part_of[loop] == part; });
        };
        if (is_next(row.size() - 1))
            return row.size() - 1;
        for (size_t i = 0; i + 1 < row.size(); ++ i)
            if (is_next(i))
                return i;
        return {};
    };
    // Both parts of a row, starting from one of its loops.
    auto split = [](const Row &row, size_t i) {
        Row in(row.rend() - i - 1, row.rend());
        Row away(row.begin() + i, row.end());
        if (i == 0 || (i + 1 < row.size() && away.size() > in.size()))
            return std::make_pair(away, Row(row.begin(), row.begin() + i));
        return std::make_pair(in, Row(row.begin() + i + 1, row.end()));
    };

    while (! rows.empty()) {
        // Start from the outline.
        auto first = std::min_element(rows.begin(), rows.end(), [&](const Row &l, const Row &r) {
            return std::make_pair(loops[l.back()].level, l.back()) < std::make_pair(loops[r.back()].level, r.back()); });
        const Row row(first->rbegin(), first->rend());
        rows.erase(first);
        parts.clear();
        std::fill(part_of.begin(), part_of.end(), none);
        if (std::optional<Spiral> spiral = make_spiral(row, nullptr))
            add_part(std::move(*spiral), row, {}, {});
        else {
            // Open the loop on its longest side, with a gap not to print its ends over each other.
            const Path &closed  = loops[row.front()].closed;
            size_t      longest = 1;
            for (size_t i = 2; i < closed.at.size(); ++ i)
                if (closed.at[i] - closed.at[i - 1] > closed.at[longest] - closed.at[longest - 1])
                    longest = i;
            Spiral single;
            single.used = 1;
            for (const Vec2d &p : stretch(loops[row.front()], 0.5 * (closed.at[longest - 1] + closed.at[longest]), 0., closed.length() - std::min(0.5 * closed.length(), clip_end), true).points)
                single.line.add(p.cast<coord_t>(), 1.);
            add_part(std::move(single), row, {}, {});
        }
        // Without a visible crossing where possible. What was tried already: the part, first and last loop of the row.
        std::set<std::pair<size_t, std::pair<size_t, size_t>>> tried[2];
        for (bool progress = true; progress;) {
            progress = false;
            for (int crossing : { 0, 1 }) {
                for (size_t p = 0; p < parts.size() && ! (crossing && progress); ++ p)
                    for (size_t r = 0; r < rows.size() && ! (crossing && progress);) {
                        const Row             row    = rows[r];
                        std::optional<size_t> start;
                        if (tried[crossing].insert({ p, { row.front(), row.back() } }).second)
                            start = entry(row, p);
                        bool joined = false;
                        if (start) {
                            auto [in, rest] = split(row, *start);
                            std::optional<Spiral> spiral = crossing ? open_loop(loops[in.front()], parts[p], spacing) : make_spiral(in, &parts[p]);
                            if (spiral) {
                                rows.erase(rows.begin() + r);
                                add_part(std::move(*spiral), in, std::move(rest), p);
                                joined = progress = true;
                            }
                        }
                        if (! joined)
                            ++ r;
                    }
                if (progress)
                    break;
            }
        }
        // Put the parts into those they start from.
        std::vector<WideLine> joined(parts.size());
        for (size_t i = parts.size(); i -- > 0;) {
            Part &part = parts[i];
            std::sort(part.children.begin(), part.children.end(), [](const auto &l, const auto &r) { return l.begin < r.begin; });
            double last = 0.;
            for (const Part::Child &child : part.children) {
                part.path.append_to(joined[i], last, child.begin);
                joined[i].add(joined[child.part]);
                joined[i].widths.back() = 1.;
                last = child.end;
            }
            part.path.append_to(joined[i], last, part.path.length());
        }
        if (joined.front().points.size() > 1) {
            smooth_steps(joined.front(), spacing);
            out.emplace_back(std::move(joined.front()));
        }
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

// What the pieces of the lines leave of the region. In strips, as it gets slow with many lines next to each other.
ExPolygons not_covered(const ExPolygon &region, const Polygons &covered, const double spacing)
{
    const BoundingBox bbox  = get_extents(region);
    const size_t      n     = size_t(std::clamp(std::min(covered.size() / 100., bbox.size().x() / (30. * spacing)), 1., 100.));
    if (n == 1)
        return diff_ex(ExPolygons{ region }, covered);
    // Overlapping, to join the gaps at the borders.
    const double             width = double(bbox.size().x()) / n;
    std::vector<BoundingBox> strips;
    for (size_t i = 0; i < n; ++ i)
        strips.emplace_back(Point(coord_t(bbox.min.x() + i * width - SCALED_EPSILON), bbox.min.y()), Point(coord_t(bbox.min.x() + (i + 1) * width + SCALED_EPSILON), bbox.max.y()));
    std::vector<Polygons>    pieces(n);
    for (const Polygon &piece : covered) {
        const BoundingBox extents = get_extents(piece);
        auto              strip   = [&](double x) { return size_t(std::clamp((x - bbox.min.x()) / width, 0., n - 1.)); };
        for (size_t i = strip(extents.min.x() - 2. * SCALED_EPSILON); i <= strip(extents.max.x() + 2. * SCALED_EPSILON); ++ i)
            // Without what is far outside of the strip, which is most of the long lines of a large area.
            if (Polygon part = ClipperUtils::clip_clipper_polygon_with_subject_bbox(piece, strips[i]); part.size() > 2)
                pieces[i].emplace_back(std::move(part));
    }
    ExPolygons out;
    for (size_t i = 0; i < n; ++ i)
        append(out, diff_ex(intersection_ex(Polygons{ strips[i].polygon() }, ClipperUtils::clip_clipper_polygons_with_subject_bbox(region, strips[i])), pieces[i]));
    return union_ex(out);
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

// The medial axis has branches to small corners of the border. Cut off a branch the line starts with, it lies within the width of the
// line it turns into.
void remove_branch(ThickPolyline &line)
{
    double length = 0.;
    for (size_t i = 1; i + 1 < line.points.size(); ++ i) {
        const Vec2d v = (line.points[i] - line.points[i - 1]).cast<double>();
        length += v.norm();
        if (length > 0.75 * std::max(line.width[2 * i - 1], line.width[2 * i]))
            break;
        if (std::abs(angle_between(v, (line.points[i + 1] - line.points[i]).cast<double>())) > 0.9) {
            line.points.erase(line.points.begin(), line.points.begin() + i);
            line.width.erase(line.width.begin(), line.width.begin() + 2 * i);
            break;
        }
    }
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
        ExPolygons        rest { region };
        for (size_t level = 0; ! rest.empty(); ++ level) {
            // Center lines of the loops, only where both sides of a loop fit.
            const ExPolygons centers = shrunk(offset2_ex(rest, float(- s), float(0.5 * s)), rest);
            for (const ExPolygon &center : centers)
                for (Polygon &polygon : to_polygons(center)) {
                    polygon.douglas_peucker(scale_(params.resolution));
                    // What is too small for a loop is filled as a gap.
                    if (polygon.size() > 2 && polygon.length() > 2. * s)
                        loops.emplace_back(polygon, level);
                }
            rest = shrunk(offset_ex(centers, float(- 0.5 * s)), centers);
        }

        // The area printed. In short pieces, 5 % wider than they are: it takes long to join lines that just touch each other.
        Polygons covered;
        auto     cover = [&covered](const Points &points, const double width, const bool is_begin, const bool is_end) {
            const size_t n = 24;
            for (size_t i = 0; i + 1 < points.size(); i += n) {
                // Together with the next line, for the corner between them.
                Polyline   piece(Points(points.begin() + i, points.begin() + std::min(points.size(), i + n + 2)));
                const auto extend = [width](Point &end, const Point &next) {
                    end += ((end - next).cast<double>().normalized() * 0.5 * width).cast<coord_t>();
                };
                if (is_begin && i == 0)
                    extend(piece.points.front(), piece.points[1]);
                if (is_end && i + n + 1 >= points.size())
                    extend(piece.points.back(), piece.points[piece.size() - 2]);
                append(covered, offset(piece, float(0.525 * width), ClipperLib::jtMiter, 3.));
            }
        };
        for (const WideLine &line : connect_loops(loops, s, std::max<double>(this->loop_clipping, 0.25 * s)))
            // Pieces of constant width.
            for (size_t i = 0; i + 1 < line.points.size();) {
                const bool is_begin = i == 0;
                double     width_min = line.widths[i], width_max = width_min, area = 0., length = 0.;
                Polyline   piece;
                piece.points.emplace_back(line.points[i]);
                for (; i + 1 < line.points.size(); ++ i) {
                    width_min = std::min(width_min, line.widths[i]);
                    width_max = std::max(width_max, line.widths[i]);
                    if (width_max - width_min > 0.12)
                        break;
                    const double l = (line.points[i + 1] - line.points[i]).cast<double>().norm();
                    area   += l * line.widths[i];
                    length += l;
                    piece.points.emplace_back(line.points[i + 1]);
                }
                const double width = s * area / length;
                cover(piece.points, width, is_begin, i + 1 == line.points.size());
                polylines_out.emplace_back(std::move(piece));
                m_polyline_spacings.emplace_back(unscaled<double>(width));
            }

        // The gaps in the middle and in corners, up to two lines wide, as the gap fill between perimeters.
        const double gap_min = 0.3 * s;
        const double gap_max = 2. * s;
        // The lines are wider here, so the outline moves in as well.
        const double wider   = 0.025 * s;
        ExPolygons   gaps;
        for (const ExPolygon &inner : offset_ex(region, float(- wider)))
            append(gaps, not_covered(inner, covered, s));
        // Simplified, the Voronoi diagram may fail with points almost on top of each other.
        gaps = expolygons_simplify(offset_ex(opening_inside(gaps, 0.5 * gap_min - wider, region), float(wider)), scale_(params.resolution));
        ThickPolylines thick;
        // The ends of the medial axis reach the border.
        auto remove_short = [s](ThickPolylines &lines) {
            for (ThickPolyline &line : lines)
                for (int side : { 0, 1 }) {
                    remove_branch(line);
                    line.reverse();
                }
            lines.erase(std::remove_if(lines.begin(), lines.end(), [s](const ThickPolyline &line) { return line.length() < s; }), lines.end());
        };
        // What the lines leave of the gaps.
        auto uncovered = [&region, s, gap_min, gap_max](const ExPolygons &areas, const ThickPolylines &lines) {
            Polygons printed;
            for (const ThickPolyline &line : lines)
                for (size_t i = 0; i + 1 < line.points.size(); ++ i)
                    append(printed, offset(Polyline(line.points[i], line.points[i + 1]), float(0.5 * std::clamp(0.5 * (line.width[2 * i] + line.width[2 * i + 1]), gap_min, gap_max))));
            ExPolygons out = opening_inside(printed.empty() ? areas : diff_ex(areas, union_(printed)), 0.25 * s, region);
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
