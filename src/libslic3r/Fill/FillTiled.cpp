///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
///|/
#include "FillTiled.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cassert>
#include <cstdint>
#include <limits>
#include <map>
#include <numeric>
#include <utility>

#include <boost/log/trivial.hpp>

#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/ExPolygon.hpp"
#include "libslic3r/ShortestPath.hpp"
#include "libslic3r/Surface.hpp"

namespace Slic3r {

namespace {

// Reproducible pseudo random number 0 to 1 of a grid cell.
double cell_random(int64_t i, int64_t j, uint32_t salt)
{
    uint64_t h = uint64_t(i) * 0x9E3779B97F4A7C15ull ^ uint64_t(j) * 0xC2B2AE3D27D4EB4Full ^ uint64_t(salt) * 0x165667B19E3779F9ull;
    h ^= h >> 33; h *= 0xFF51AFD7ED558CCDull;
    h ^= h >> 33; h *= 0xC4CEB9FE1A85EC53ull;
    h ^= h >> 33;
    return double(h >> 11) / double(1ull << 53);
}

int64_t positive_mod(int64_t a, int64_t b) { return ((a % b) + b) % b; }

// Keep the side of a convex polygon closer to a than to b.
std::vector<Vec2d> clip_closer(const std::vector<Vec2d> &polygon, const Vec2d &a, const Vec2d &b)
{
    const Vec2d  normal = b - a;
    const double limit  = normal.dot(0.5 * (a + b));
    std::vector<Vec2d> out;
    for (size_t i = 0; i < polygon.size(); ++ i) {
        const Vec2d &p  = polygon[i];
        const Vec2d &q  = polygon[(i + 1) % polygon.size()];
        const double dp = normal.dot(p) - limit;
        const double dq = normal.dot(q) - limit;
        if (dp <= 0.)
            out.emplace_back(p);
        if ((dp < 0. && dq > 0.) || (dp > 0. && dq < 0.))
            out.emplace_back(p + (q - p) * (dp / (dp - dq)));
    }
    return out;
}

// Points per circle of the fish scales, a multiple of 4. The same for all the circles of a scale, so they stay parallel.
int circle_points(const double radius) { return std::clamp(4 * int(std::ceil(0.25 * M_PI / std::sqrt(2. * 0.005 / radius))), 64, 720); }

// Clipper splits a closed line at its start: join the parts again.
void join_split_lines(Polylines &lines)
{
    for (size_t i = 0; i < lines.size(); ++ i)
        for (size_t j = 0; j < lines.size(); ++ j)
            if (i != j && lines[i].size() > 1 && lines[j].size() > 1 && (lines[i].last_point() - lines[j].first_point()).cast<double>().norm() < SCALED_EPSILON) {
                lines[i].points.insert(lines[i].points.end(), lines[j].points.begin() + 1, lines[j].points.end());
                lines[j].points.clear();
            }
}

// Arcs around center, half a spacing from the border of the expolygon, from the outer to the inner ones. The ends of neighbor arcs
// are connected along the border. first_ring: radius of the smallest circle in spacings. Distances scaled.
Polylines fill_by_arcs(const ExPolygon &expolygon, const Point &center, const double rotation, const double spacing, const double overlap, const double first_ring)
{
    const ExPolygons inner = offset_ex(expolygon, float(overlap - 0.5 * spacing));
    if (inner.empty())
        return {};
    double radius_max = 0.;
    for (const ExPolygon &ex : inner)
        for (const Point &p : ex.contour.points)
            radius_max = std::max(radius_max, (p - center).cast<double>().norm());
    const int n = circle_points(unscaled<double>(radius_max));

    struct Chain { Polyline line; int ring; };
    std::vector<Chain> chains;
    for (int ring = int(std::ceil(radius_max / spacing)); ring >= 0; -- ring) {
        const double radius = (ring + first_ring) * spacing;
        // The circle starts below the center, where it is covered by the next scale.
        Polyline circle;
        for (int i = 0; i <= n; ++ i) {
            const double a = rotation - 0.5 * M_PI + 2. * M_PI * (i % n) / n;
            circle.points.emplace_back(center + Point((radius * Vec2d(std::cos(a), std::sin(a))).cast<coord_t>()));
        }
        Polylines arcs = intersection_pl(Polylines{ circle }, inner);
        join_split_lines(arcs);
        for (Polyline &arc : arcs) {
            if (arc.size() < 2)
                continue;
            // Connect to the closest end of the last circle.
            Chain *best    = nullptr;
            bool   reverse = false;
            double best_d  = 4. * spacing;
            for (Chain &chain : chains)
                if (chain.ring == ring + 1)
                    for (bool r : { false, true })
                        if (const double d = ((r ? arc.last_point() : arc.first_point()) - chain.line.last_point()).cast<double>().norm(); d < best_d) {
                            best    = &chain;
                            best_d  = d;
                            reverse = r;
                        }
            if (reverse)
                arc.reverse();
            if (best == nullptr)
                chains.push_back({ std::move(arc), ring });
            else {
                best->line.append(arc);
                best->ring = ring;
            }
        }
    }
    Polylines out;
    for (Chain &chain : chains) {
        chain.line.remove_duplicate_points();
        if (chain.line.size() > 1)
            out.emplace_back(std::move(chain.line));
    }
    return out;
}

struct LineGrid {
    coordf_t spacing;
    // Position across the lines, scaled. The lines start half a spacing from it.
    double   border;
};

// Lines filling the width of a tile between its borders parallel to the lines with the nearest whole number of lines.
// A tile without such a border on one or both sides ends in a tip there. The last line is where it just fits into the tip: half a
// spacing from the end of the tip there is no room for it, which would leave a hole.
// fill_surface_by_lines() on its own takes the width of the bounding box, which leaves a gap at the border of tiles cut by the
// outline, and only widens the spacing, by 20% at most, which leaves a gap in tiles a few lines wide.
// normal: direction across the lines. overlap: of the lines over the border of the tile, mm.
LineGrid fit_lines(const ExPolygon &expolygon, const double normal, const coordf_t line_spacing, const coordf_t overlap)
{
    ExPolygon rotated = expolygon;
    rotated.rotate(- normal);
    const double spacing_scaled = scale_(line_spacing);

    // Edges parallel to the lines (within 2 degrees): length per position.
    std::vector<std::pair<double, double>> borders;
    for (const Line &line : to_lines(rotated)) {
        const Vec2d v = (line.b - line.a).cast<double>();
        if (std::abs(v.x()) > 0.035 * std::abs(v.y()))
            continue;
        const double position = 0.5 * (double(line.a.x()) + double(line.b.x()));
        auto it = std::find_if(borders.begin(), borders.end(), [&](const auto &b) { return std::abs(b.first - position) < 0.1 * spacing_scaled; });
        if (it == borders.end())
            borders.emplace_back(position, std::abs(v.y()));
        else
            it->second += std::abs(v.y());
    }
    std::sort(borders.begin(), borders.end(), [](const auto &l, const auto &r) { return l.second > r.second || (l.second == r.second && l.first < r.first); });
    // Short edges don't matter.
    borders.erase(std::find_if(borders.begin(), borders.end(), [&](const auto &b) { return b.second < 2. * spacing_scaled; }), borders.end());

    auto fit = [line_spacing](const double width_scaled, const double num_spacings) {
        return std::clamp(unscaled<double>(width_scaled) / num_spacings, 0.8 * line_spacing, 1.2 * line_spacing);
    };
    const double first  = borders.empty() ? 0. : borders.front().first;
    const auto   second = std::find_if(borders.begin(), borders.end(), [&](const auto &b) { return std::abs(b.first - first) > 0.75 * spacing_scaled; });
    if (second != borders.end()) {
        const double width = std::abs(second->first - first);
        return { fit(width, std::max(1., std::round(width / spacing_scaled))), first };
    }

    // The ends of the lines are inside of this. The line in a tip has some length, so it isn't lost by rounding.
    const ExPolygons inner = offset_ex(rotated, float(scale_(overlap) - 0.5 * spacing_scaled));
    if (inner.empty())
        return { line_spacing, borders.empty() ? double(get_extents(rotated).min.x()) : first };
    const BoundingBox bbox = get_extents(inner);
    const double      lo   = double(bbox.min.x()) + 0.03 * spacing_scaled;
    const double      hi   = double(bbox.max.x()) - 0.03 * spacing_scaled;
    if (! borders.empty()) {
        // From the border to the line in the tip.
        const double width = std::max(hi - first, first - lo);
        return { fit(width, std::max(1., std::round(width / spacing_scaled + 0.5)) - 0.5), first };
    }
    if (hi - lo < 0.5 * spacing_scaled)
        // Room for a single line.
        return { line_spacing, 0.5 * (lo + hi - spacing_scaled) };
    const double spacing = fit(hi - lo, std::max(1., std::round((hi - lo) / spacing_scaled)));
    return { spacing, lo - 0.5 * scale_(spacing) };
}

// A part of the surface filled with lines of a single direction.
struct Piece {
    ExPolygons  expolygons;
    float       angle;
    BoundingBox bbox;
    double      area;
    // Too narrow to be filled by its own lines, to be merged with a neighbor.
    bool        narrow;
    bool        arcs;
    Point       center;

    Piece(ExPolygons &&expolygons_in, const FillTiled::Tile &tile, bool narrow) :
        expolygons(std::move(expolygons_in)), angle(tile.angle), narrow(narrow), arcs(tile.arcs), center(tile.center) { this->update(); }
    void update() { bbox = get_extents(expolygons); area = Slic3r::area(expolygons); }
};

void add_to_piece(Piece &piece, ExPolygons &&added)
{
    append(piece.expolygons, std::move(added));
    piece.expolygons = union_safety_offset_ex(piece.expolygons);
    piece.update();
}

// Width of the expolygons in a direction.
double width_across(const ExPolygons &expolygons, const Vec2d &direction)
{
    double lo = std::numeric_limits<double>::max(), hi = - lo;
    for (const ExPolygon &expolygon : expolygons)
        for (const Point &p : expolygon.contour.points) {
            const double d = direction.dot(p.cast<double>());
            lo = std::min(lo, d);
            hi = std::max(hi, d);
        }
    return hi - lo;
}

// Direction in which the expolygons are the narrowest, in steps of 3 degrees.
Vec2d narrow_direction(const ExPolygons &expolygons)
{
    Vec2d  best(1., 0.);
    double best_width = std::numeric_limits<double>::max();
    for (int degrees = 0; degrees < 180; degrees += 3) {
        const Vec2d dir(std::cos(degrees * M_PI / 180.), std::sin(degrees * M_PI / 180.));
        if (const double width = width_across(expolygons, dir); width < best_width) {
            best_width = width;
            best       = dir;
        }
    }
    return best;
}

// The area the polygons pass when they are moved.
Polygons swept(const Polygons &polygons, const Point &move)
{
    Polygons out = polygons;
    for (const Polygon &polygon : polygons) {
        out.emplace_back(polygon);
        out.back().translate(move);
        for (const Line &line : polygon.lines()) {
            Polygon side({ line.a, line.b, line.b + move, line.a + move });
            side.make_counter_clockwise();
            out.emplace_back(std::move(side));
        }
    }
    return union_(out);
}

// The outline of the surface cuts tiles into strips narrower than a few lines, which would stay empty or badly filled.
// Such strips are given to the neighbor tiles in front of them, a cut off corner to one of its neighbors.
void merge_narrow_pieces(std::vector<Piece> &pieces, const double line_spacing, const double narrow_radius)
{
    std::vector<size_t> narrow;
    for (size_t i = 0; i < pieces.size(); ++ i)
        if (pieces[i].narrow)
            narrow.emplace_back(i);
    std::stable_sort(narrow.begin(), narrow.end(), [&pieces](size_t l, size_t r) { return pieces[l].area < pieces[r].area; });

    for (size_t idx : narrow) {
        Piece &piece = pieces[idx];
        // It may have grown by the smaller ones merged into it.
        if (! opening_ex(piece.expolygons, float(narrow_radius)).empty())
            continue;
        const Polygons grown      = offset(piece.expolygons, float(0.25 * line_spacing));
        BoundingBox    grown_bbox = get_extents(grown);
        // Neighbors by the length of the shared border, more than a touching corner.
        std::vector<std::pair<double, size_t>> neighbors;
        for (size_t i = 0; i < pieces.size(); ++ i)
            if (i != idx && ! pieces[i].expolygons.empty() && pieces[i].bbox.overlap(grown_bbox))
                if (const double shared = area(intersection_ex(pieces[i].expolygons, grown)); shared > 0.1 * line_spacing * line_spacing)
                    neighbors.emplace_back(shared, i);
        if (neighbors.empty())
            continue;
        std::sort(neighbors.begin(), neighbors.end(), [](const auto &l, const auto &r) { return l.first > r.first || (l.first == r.first && l.second < r.second); });
        // Each neighbor gets the part of the strip in front of it, found by moving the neighbor across the strip. If one neighbor
        // got all of it, its width would no longer be the width of its tile and its lines would not end at its borders.
        // Corners are not divided: that would add a short border at an odd angle.
        ExPolygons rest = std::move(piece.expolygons);
        piece.expolygons.clear();
        const Vec2d across = narrow_direction(rest);
        if (neighbors.size() > 1 && width_across(rest, Vec2d(- across.y(), across.x())) > 3.5 * width_across(rest, across)) {
            const double reach = 2. * narrow_radius + line_spacing;
            const Point  move  = (reach * across).cast<coord_t>();
            BoundingBox  bbox  = get_extents(rest);
            bbox.offset(reach);
            for (const auto &[shared, i] : neighbors) {
                const Polygons neighbor = ClipperUtils::clip_clipper_polygons_with_subject_bbox(pieces[i].expolygons, bbox);
                Polygons       in_front = swept(neighbor, move);
                append(in_front, swept(neighbor, - move));
                in_front = intersection(to_polygons(rest), in_front);
                if (area(in_front) < 0.25 * line_spacing * line_spacing)
                    continue;
                rest = diff_ex(rest, in_front);
                add_to_piece(pieces[i], union_ex(in_front));
                if (rest.empty())
                    break;
            }
        }
        if (! rest.empty())
            add_to_piece(pieces[neighbors.front().second], std::move(rest));
    }
    pieces.erase(std::remove_if(pieces.begin(), pieces.end(), [](const Piece &p) { return p.expolygons.empty(); }), pieces.end());
}

// How far the lines of a tile overlap the outline of the tiles, scaled. angle_sin: sine of the angle between the lines and the border.
// Lines turning around at a border leave a small triangle between them and the border. It is closed when the round corners of the
// lines meet at the edge of the outline. Lines parallel to the outline lie next to it as next to each other.
// margin: added to it, as printed lines are narrower at their ends than planned, see infill_overlap.
double outline_overlap(const double angle_sin, const double spacing, const double width, const double margin)
{
    // Parallel, the same limit as in fit_lines().
    if (angle_sin < 0.035)
        return 0.;
    const double corners = 0.5 * std::sqrt(std::max(0., width * width - spacing * spacing));
    const double overlap = 0.5 * spacing - corners - 0.5 * (width - spacing);
    // The triangles are larger where the lines are slanted to the border. Limited, as only every second pair of lines leaves one: what is
    // left of them is about as small as at the perimeters.
    const double closed = std::clamp(overlap / angle_sin, 0., 0.35 * spacing);
    // The lines end inside of the outline, they don't reach the next tile.
    return std::min(closed + margin / angle_sin, 0.8 * spacing);
}

// Lines at a few degrees to the outline leave a long thin gap next to it: the angle to turn them by, so they are parallel to the longest
// border at less than 10 degrees to them. normal: direction across the lines.
double turn_to_outline(const Polylines &borders, const double normal, const double spacing)
{
    double turn    = 0.;
    double longest = 4. * spacing;
    for (const Polyline &border : borders)
        for (size_t i = 1; i < border.size(); ++ i) {
            const Vec2d v = (border.points[i] - border.points[i - 1]).cast<double>();
            if (v.norm() <= longest)
                continue;
            // Angle of the border to the lines, - 90 to 90 degrees.
            const double angle = std::remainder(std::atan2(v.y(), v.x()) - normal - 0.5 * M_PI, M_PI);
            if (std::abs(angle) < 10. * M_PI / 180.) {
                turn    = angle;
                longest = v.norm();
            }
        }
    return turn;
}

// The parts of the borders inside or outside of the polygons. The segments are clipped one by one and joined again: Clipper can
// return the points of an open line in the wrong order when it starts with a horizontal segment.
Polylines clip_borders(const Lines &borders, const Polygons &clip, bool inside)
{
    return chain_lines(inside ? intersection_ln(borders, clip) : diff_ln(borders, clip), SCALED_EPSILON);
}

// The part of a tile left for its lines, inside of the outline printed along borders. normal: direction across the lines.
ExPolygons inside_outline(const ExPolygon &expolygon, const Polylines &borders, const Piece &piece, const double normal, const double spacing, const double width, const double margin)
{
    // Segments of the border by their overlap.
    std::map<int64_t, Polylines> segments;
    for (const Polyline &border : borders)
        for (size_t i = 1; i < border.size(); ++ i) {
            const Vec2d  v      = (border.points[i] - border.points[i - 1]).cast<double>();
            const Vec2d  middle = 0.5 * (border.points[i] + border.points[i - 1]).cast<double>();
            const Vec2d  across = piece.arcs ? Vec2d((middle - piece.center.cast<double>()).normalized()) : Vec2d(std::cos(normal), std::sin(normal));
            const double length = v.norm();
            if (length == 0.)
                continue;
            const double overlap = outline_overlap(std::abs(across.dot(v)) / length, spacing, width, margin);
            segments[int64_t(std::lround(100. * overlap / spacing))].emplace_back(border.points[i - 1], border.points[i]);
        }
    Polygons outline;
    for (const auto &[overlap, lines] : segments)
        append(outline, offset(lines, float((0.5 - 0.01 * double(overlap)) * spacing), ClipperLib::jtSquare, 0., ClipperLib::etOpenSquare));
    return diff_ex(ExPolygons{ expolygon }, outline);
}

struct FilledPart {
    Polylines polylines;
    coordf_t  spacing;
};

// Cuts the lines of a tile into the lines and their connections along the border, printed in one go, the connections thicker.
void append_with_thick_turns(std::vector<FilledPart> &parts, const Polylines &polylines, const Piece &piece, const double normal, const coordf_t spacing)
{
    static constexpr const double turn_flow     = 1.3;
    static constexpr const double max_flow      = 1.6;
    const double                  spacing_scaled = scale_(spacing);
    for (const Polyline &polyline : polylines) {
        // First point, length and kind of the lines and connections.
        struct Run { size_t first, last; double length; bool turn; };
        std::vector<Run> runs;
        for (size_t i = 1; i < polyline.size(); ++ i) {
            const Vec2d a      = polyline.points[i - 1].cast<double>();
            const Vec2d v      = polyline.points[i].cast<double>() - a;
            const Vec2d across = piece.arcs ? Vec2d((a + 0.5 * v - piece.center.cast<double>()).normalized()) : Vec2d(std::cos(normal), std::sin(normal));
            const bool  turn   = std::abs(across.dot(v)) > 0.25 * v.norm();
            if (runs.empty() || runs.back().turn != turn)
                runs.push_back({ i - 1, i, 0., turn });
            runs.back().last    = i;
            runs.back().length += v.norm();
        }
        // In a tip the lines end in a tiny zig-zag: print the last stroke by a thicker connection.
        double dropped_first = 0., dropped_last = 0.;
        auto   tiny_end      = [&runs, spacing_scaled](const Run &end, const Run &next) {
            return runs.size() > 3 && ! end.turn && end.length < spacing_scaled && next.turn && end.length < next.length;
        };
        if (tiny_end(runs.back(), runs[runs.size() - 2 + (runs.size() < 2)])) {
            dropped_last = runs.back().length;
            runs.pop_back();
        }
        if (tiny_end(runs.front(), runs[runs.size() > 1])) {
            dropped_first = runs.front().length;
            runs.erase(runs.begin());
        }
        for (size_t i = 0; i < runs.size(); ++ i) {
            const Run &run  = runs[i];
            double     flow = 1.;
            // Long ones are lines along the border.
            if (run.turn && run.length < 4. * spacing_scaled)
                flow = std::min(max_flow, turn_flow + ((i == 0 ? dropped_first : 0.) + (i + 1 == runs.size() ? dropped_last : 0.)) / run.length);
            parts.push_back({ { Polyline(Points(polyline.points.begin() + run.first, polyline.points.begin() + run.last + 1)) }, flow * spacing });
        }
    }
}

// Cuts a line in two, distance from its start.
std::pair<Polyline, Polyline> cut_line(const Polyline &line, const double distance)
{
    Polyline first = line, second = line;
    first.clip_end(line.length() - distance);
    second.reverse();
    second.clip_end(distance);
    second.reverse();
    // The same point, not two rounded ones.
    second.points.front() = first.points.back();
    return { std::move(first), std::move(second) };
}

// Lets the ends of an outline reach into the lines they meet: ending at their side leaves a pinhole, most of all outside of a corner.
void extend_to_lines(Polyline &line, const Polylines &others, const double spacing)
{
    if (line.first_point() == line.last_point())
        return;
    for (int end = 0; end < 2; ++ end) {
        line.reverse();
        const Vec2d last = line.points.back().cast<double>();
        const Vec2d v    = last - line.points[line.size() - 2].cast<double>();
        // The ends at the perimeters stay where they are.
        const bool  meets = std::any_of(others.begin(), others.end(), [&](const Polyline &other) {
            const Lines lines = other.lines();
            return std::any_of(lines.begin(), lines.end(), [&](const Line &l) { return l.distance_to(line.points.back()) < 0.6 * spacing; });
        });
        if (meets && v.norm() > 0.)
            line.points.back() = (last + v.normalized() * 0.35 * spacing).cast<coord_t>();
    }
}

// Cuts an outline to print its ends and its corners thicker: the nozzle drags the line inwards at a sharp corner and leaves a hole
// outside of it.
std::vector<FilledPart> thick_outline_corners(const Polyline &line, const coordf_t spacing)
{
    static constexpr const double thick_flow    = 1.6;
    static constexpr const double max_cos       = 0.7; // Turning by more than 45 degrees.
    const double                  end_length    = scale_(3. * spacing);
    const double                  corner_length = scale_(2. * spacing);
    const double                  length        = line.length();
    // Distances from the start of the line.
    std::vector<std::pair<double, double>> thick;
    auto add = [&thick, length](double from, double to) {
        from = std::max(from, 0.);
        to   = std::min(to, length);
        if (! thick.empty() && from <= thick.back().second + SCALED_EPSILON)
            thick.back().second = std::max(thick.back().second, to);
        else
            thick.emplace_back(from, to);
    };
    const bool closed = line.first_point() == line.last_point();
    if (! closed)
        add(0., end_length);
    double distance = 0.;
    for (size_t i = 1; i + 1 < line.size(); ++ i) {
        const Vec2d before = (line.points[i] - line.points[i - 1]).cast<double>();
        const Vec2d after  = (line.points[i + 1] - line.points[i]).cast<double>();
        distance += before.norm();
        if (before.dot(after) < max_cos * before.norm() * after.norm())
            add(distance - corner_length, distance + corner_length);
    }
    if (! closed)
        add(length - end_length, length);

    std::vector<FilledPart> out;
    Polyline rest     = line;
    double   position = 0.;
    auto     print_to = [&](const double to, const double flow) {
        if (to - position < SCALED_EPSILON)
            return;
        if (length - to < SCALED_EPSILON) {
            out.push_back({ { std::move(rest) }, flow * spacing });
        } else {
            auto [part, remaining] = cut_line(rest, to - position);
            out.push_back({ { std::move(part) }, flow * spacing });
            rest = std::move(remaining);
        }
        position = to;
    };
    for (const auto &[from, to] : thick) {
        print_to(from, 1.);
        print_to(to, thick_flow);
    }
    print_to(length, 1.);
    return out;
}

// Plastic per area around each point of a surface, 1 = a full layer. Outside of the surface counts as full: the perimeters are there.
class PlasticMap
{
public:
    explicit PlasticMap(const ExPolygon &surface) :
        m_cell(scale_(0.2))
    {
        BoundingBox bbox = get_extents(surface);
        // The average reaches this far.
        bbox.offset(scale_(2.));
        m_origin  = bbox.min.cast<double>();
        m_columns = size_t(double(bbox.size().x()) / m_cell) + 1;
        m_rows    = size_t(double(bbox.size().y()) / m_cell) + 1;
        m_outside.assign(m_columns * m_rows, 1.f);
        // Between every second pair of borders crossed by a row of cells is the inside.
        std::vector<std::vector<double>> crossings(m_rows);
        for (const Line &line : to_lines(surface)) {
            Vec2d a = (line.a.cast<double>() - m_origin) / m_cell, b = (line.b.cast<double>() - m_origin) / m_cell;
            if (a.y() > b.y())
                std::swap(a, b);
            for (size_t row = size_t(std::max(0., std::ceil(a.y() - 0.5))); row < m_rows && double(row) + 0.5 < b.y(); ++ row)
                crossings[row].emplace_back(a.x() + (b.x() - a.x()) * (double(row) + 0.5 - a.y()) / (b.y() - a.y()));
        }
        for (size_t row = 0; row < m_rows; ++ row) {
            std::vector<double> &xs = crossings[row];
            std::sort(xs.begin(), xs.end());
            for (size_t i = 1; i < xs.size(); i += 2)
                for (size_t column = size_t(std::max(0., std::ceil(xs[i - 1] - 0.5))); column < m_columns && double(column) + 0.5 < xs[i]; ++ column)
                    m_outside[row * m_columns + column] = 0.f;
        }
        this->clear();
    }

    void  clear() { m_plastic = m_outside; }
    // area: printed around this point, scaled.
    void  add(const Vec2d &point, const double area) { m_plastic[this->index(point)] += float(area / (m_cell * m_cell)); }
    float at(const Vec2d &point) const { return m_plastic[this->index(point)]; }
    // Weighted average around each cell, about 1.5 mm wide: plastic flows a bit to the side.
    void  spread()
    {
        static constexpr const int   reach = 7;
        static constexpr const float sigma = 2.5f;
        std::array<float, 2 * reach + 1> weights;
        for (int i = - reach; i <= reach; ++ i)
            weights[i + reach] = std::exp(-0.5f * float(i * i) / (sigma * sigma));
        const float sum = std::accumulate(weights.begin(), weights.end(), 0.f);
        const auto  along = [&](const size_t lines, const size_t length, const size_t next_line, const size_t next) {
            std::vector<float> line(length);
            for (size_t l = 0; l < lines; ++ l) {
                float *first = m_plastic.data() + l * next_line;
                for (size_t i = 0; i < length; ++ i)
                    line[i] = first[i * next];
                for (size_t i = 0; i < length; ++ i) {
                    float value = 0.f;
                    for (int k = - reach; k <= reach; ++ k)
                        // Full beyond the edge of the map.
                        value += weights[k + reach] * (int64_t(i) + k < 0 || i + k >= length ? 1.f : line[i + k]);
                    first[i * next] = value / sum;
                }
            }
        };
        along(m_rows, m_columns, m_columns, 1);
        along(m_columns, m_rows, 1, m_columns);
    }

private:
    size_t index(const Vec2d &point) const
    {
        const Vec2d p = (point - m_origin) / m_cell;
        return std::min(m_rows - 1, size_t(std::max(0., p.y()))) * m_columns + std::min(m_columns - 1, size_t(std::max(0., p.x())));
    }

    double             m_cell;
    Vec2d              m_origin;
    size_t             m_columns, m_rows;
    std::vector<float> m_outside, m_plastic;
};

// Prints the lines thinner where too much plastic would pile up: many short lines and outlines meet at the tips of the tiles. Only where
// other lines cover what a thinner line leaves free, so this never opens a gap. The lines are cut there, each piece starts where the last
// one ends. spacings: of the polylines. max_plastic: 1 = a full layer. Never narrower than layer_height, the thicker turns and corners not narrower than line_spacing: real
// lines leave holes there.
void limit_plastic(Polylines &polylines, std::vector<coordf_t> &spacings, const ExPolygon &surface, const coordf_t line_spacing, const coordf_t layer_height, const double max_plastic)
{
    static constexpr const int    max_steps     = 6;
    static constexpr const double flow_step     = 0.1;
    // Printed lines are narrower than calculated where they turn or end.
    static constexpr const double real_width    = 0.88;
    const double                  piece_length  = scale_(0.5);
    const double                  sample_length = scale_(0.1);

    struct Sample { Vec2d point; Vec2d across; double length; };
    struct Piece  { size_t polyline; size_t first, last; int steps { 0 }; };
    std::vector<Sample> samples;
    std::vector<Piece>  pieces;
    for (size_t i = 0; i < polylines.size(); ++ i) {
        const double length   = polylines[i].length();
        const size_t n        = std::max<size_t>(1, size_t(std::lround(length / piece_length)));
        const size_t first    = pieces.size();
        for (size_t j = 0; j < n; ++ j)
            pieces.push_back({ i, samples.size(), samples.size() });
        double position = 0.;
        for (const Line &line : polylines[i].lines()) {
            const Vec2d a = line.a.cast<double>(), v = line.b.cast<double>() - a;
            const double l = v.norm();
            if (l == 0.)
                continue;
            const size_t m = size_t(l / sample_length) + 1;
            for (size_t j = 0; j < m; ++ j) {
                Piece &piece = pieces[first + std::min(n - 1, size_t((position + l * (double(j) + 0.5) / double(m)) / length * double(n)))];
                if (piece.last == piece.first)
                    piece.first = samples.size();
                samples.push_back({ a + v * ((double(j) + 0.5) / double(m)), Vec2d(- v.y(), v.x()) / l, l / double(m) });
                piece.last = samples.size();
            }
            position += l;
        }
    }
    const auto spacing_of = [&](const Piece &piece, const int steps) {
        const coordf_t spacing = spacings[piece.polyline];
        const coordf_t least   = spacing > 1.15 * line_spacing ? line_spacing : layer_height;
        return steps == 0 ? spacing : std::min(spacing, std::max(least, (1. - flow_step * steps) * spacing));
    };
    // Half of the printed width.
    const auto radius_of = [&](const Piece &piece, const int steps) {
        return 0.5 * real_width * scale_(spacing_of(piece, steps) + layer_height * (1. - 0.25 * M_PI));
    };

    // The pieces by the cells of a grid, no line reaches further than one cell.
    double cell = scale_(0.1);
    for (const Piece &piece : pieces)
        cell = std::max(cell, radius_of(piece, 0));
    const BoundingBox bbox    = get_extents(polylines);
    const Vec2d       origin  = bbox.min.cast<double>() - Vec2d(cell, cell);
    const size_t      columns = size_t(double(bbox.size().x()) / cell) + 3, rows = size_t(double(bbox.size().y()) / cell) + 3;
    const auto        cell_of = [&](const Vec2d &point) {
        const Vec2d p = (point - origin) / cell;
        return std::pair<size_t, size_t>(std::clamp(p.x(), 0., double(columns - 1)), std::clamp(p.y(), 0., double(rows - 1)));
    };
    std::vector<std::vector<uint32_t>> cells(columns * rows);
    for (size_t i = 0; i < pieces.size(); ++ i)
        for (size_t j = pieces[i].first; j < pieces[i].last; ++ j) {
            const auto [column, row] = cell_of(samples[j].point);
            if (std::vector<uint32_t> &list = cells[row * columns + column]; list.empty() || list.back() != i)
                list.emplace_back(uint32_t(i));
        }
    const auto covered = [&](const Vec2d &point, const size_t except) {
        const auto [column, row] = cell_of(point);
        for (size_t y = std::max<size_t>(row, 1) - 1; y <= std::min(row + 1, rows - 1); ++ y)
            for (size_t x = std::max<size_t>(column, 1) - 1; x <= std::min(column + 1, columns - 1); ++ x)
                for (const size_t i : cells[y * columns + x])
                    if (i != except) {
                        const double radius = radius_of(pieces[i], pieces[i].steps);
                        for (size_t j = pieces[i].first; j < pieces[i].last; ++ j)
                            if ((samples[j].point - point).squaredNorm() < radius * radius)
                                return true;
                    }
        return false;
    };
    const auto can_be_thinner = [&](const size_t i) {
        const Piece &piece = pieces[i];
        const double now = radius_of(piece, piece.steps), then = radius_of(piece, piece.steps + 1);
        if (now - then < SCALED_EPSILON)
            return false;
        for (size_t j = piece.first; j < piece.last; ++ j)
            for (const double radius : { now, 0.5 * (now + then), then })
                for (const double side : { -1., 1. })
                    if (! covered(samples[j].point + side * radius * samples[j].across, i))
                        return false;
        return true;
    };

    PlasticMap map(surface);
    // One step at a time: a thinner line leaves less for its neighbors too.
    for (int round = 0; round < max_steps; ++ round) {
        map.clear();
        for (const Piece &piece : pieces)
            for (size_t j = piece.first; j < piece.last; ++ j)
                map.add(samples[j].point, samples[j].length * scale_(spacing_of(piece, piece.steps)));
        map.spread();
        bool changed = false;
        for (size_t i = 0; i < pieces.size(); ++ i) {
            Piece &piece = pieces[i];
            if (piece.first == piece.last || map.at(samples[(piece.first + piece.last) / 2].point) <= max_plastic || ! can_be_thinner(i))
                continue;
            ++ piece.steps;
            changed = true;
        }
        if (! changed)
            break;
    }

    Polylines             polylines_out;
    std::vector<coordf_t> spacings_out;
    for (size_t begin = 0, end = 0; begin < pieces.size(); begin = end) {
        const size_t i = pieces[begin].polyline;
        while (end < pieces.size() && pieces[end].polyline == i)
            ++ end;
        const double piece_size = polylines[i].length() / double(end - begin);
        Polyline     rest       = std::move(polylines[i]);
        for (size_t j = begin, first = begin; j < end; ++ j)
            if (j + 1 == end || pieces[j + 1].steps != pieces[j].steps) {
                spacings_out.emplace_back(spacing_of(pieces[j], pieces[j].steps));
                if (j + 1 == end)
                    polylines_out.emplace_back(std::move(rest));
                else {
                    auto [piece, remaining] = cut_line(rest, double(j + 1 - first) * piece_size);
                    polylines_out.emplace_back(std::move(piece));
                    rest  = std::move(remaining);
                    first = j + 1;
                }
            }
    }
    polylines = std::move(polylines_out);
    spacings  = std::move(spacings_out);
}

} // namespace

std::vector<FillTiled::Tile> FillTiled::make_tiles(InfillPattern pattern, double tile_size, double line_spacing, const BoundingBox &bbox, const Point &center, double rotation)
{
    const double cos_a = std::cos(rotation);
    const double sin_a = std::sin(rotation);

    // Extents of bbox in the coordinate system of the pattern, mm.
    Vec2d lo(std::numeric_limits<double>::max(), std::numeric_limits<double>::max());
    Vec2d hi = - lo;
    for (const Point &corner : { bbox.min, Point(bbox.max.x(), bbox.min.y()), bbox.max, Point(bbox.min.x(), bbox.max.y()) }) {
        const Vec2d d = unscaled<double>(Point(corner - center));
        const Vec2d p(cos_a * d.x() + sin_a * d.y(), cos_a * d.y() - sin_a * d.x());
        lo = lo.cwiseMin(p);
        hi = hi.cwiseMax(p);
    }

    std::vector<Tile> tiles;
    auto add = [&](const std::vector<Vec2d> &points, double angle) {
        Polygon polygon;
        polygon.points.reserve(points.size());
        for (const Vec2d &p : points)
            polygon.points.emplace_back(center + scaled<coord_t>(Vec2d(cos_a * p.x() - sin_a * p.y(), sin_a * p.x() + cos_a * p.y())));
        polygon.remove_duplicate_points();
        if (polygon.size() < 3)
            return;
        polygon.make_counter_clockwise();
        if (get_extents(polygon).overlap(bbox))
            tiles.push_back({ std::move(polygon), float(angle) });
    };
    auto add_rectangle = [&add](double x, double y, double w, double h, double angle) {
        add({ { x, y }, { x + w, y }, { x + w, y + h }, { x, y + h } }, angle);
    };
    auto index = [](double coordinate, double step) { return int64_t(std::floor(coordinate / step)); };

    switch (pattern) {
    case ipBasketWeave:
    {
        // Squares, the lines of neighbors at 90 degrees.
        const double a = std::max(tile_size, 4. * line_spacing);
        for (int64_t j = index(lo.y(), a); j <= index(hi.y(), a); ++ j)
            for (int64_t i = index(lo.x(), a); i <= index(hi.x(), a); ++ i)
                add_rectangle(i * a, j * a, a, a, positive_mod(i + j, 2) == 0 ? 0. : 0.5 * M_PI);
        break;
    }
    case ipHerringbone:
    {
        // Planks of 3 x 1 squares, the lines along the planks. On row j a horizontal plank starts at columns i = j (mod 6),
        // the 3 squares between the horizontal planks belong to vertical ones.
        const double w = std::max(tile_size / 3., 4. * line_spacing);
        for (int64_t j = index(lo.y(), w) - 3; j <= index(hi.y(), w); ++ j)
            for (int64_t i = index(lo.x(), w) - 3; i <= index(hi.x(), w); ++ i)
                switch (positive_mod(i - j, 6)) {
                case 0: add_rectangle(i * w, j * w, 3. * w, w, 0.); break;
                // Lowest square of a vertical plank.
                case 5: add_rectangle(i * w, j * w, w, 3. * w, 0.5 * M_PI); break;
                default: break;
                }
        break;
    }
    case ipTumblingBlocks:
    {
        // Hexagons split into 3 rhombi (the faces of a cube), the lines along an edge of the rhombus: 3 directions, 60 degrees apart.
        const double a  = std::max(tile_size, 5. * line_spacing);
        const double dx = std::sqrt(3.) * a;
        const double dy = 1.5 * a;
        Vec2d corners[7];
        for (int k = 0; k < 7; ++ k)
            corners[k] = a * Vec2d(std::cos(M_PI * (1. + 2. * k) / 6.), std::sin(M_PI * (1. + 2. * k) / 6.));
        for (int64_t j = index(lo.y(), dy) - 1; j <= index(hi.y(), dy) + 1; ++ j)
            for (int64_t i = index(lo.x(), dx) - 1; i <= index(hi.x(), dx) + 1; ++ i) {
                const Vec2d c((double(i) + 0.5 * double(positive_mod(j, 2))) * dx, double(j) * dy);
                for (int k = 0; k < 6; k += 2)
                    add({ c, c + corners[k], c + corners[k + 1], c + corners[k + 2] }, M_PI * (1. + 2. * k) / 6.);
            }
        break;
    }
    case ipSunburst:
    {
        // Wedges around a 16-sided center, the lines alternating between along one border of the wedge and across it.
        constexpr int n      = 16;
        const double  half   = M_PI / n;
        // The narrow end of a wedge is at least 5 lines wide.
        const double  r_in   = std::max(0.5 * tile_size, 2.5 * line_spacing / std::sin(half));
        const double  r_out  = (std::max({ std::abs(lo.x()), std::abs(hi.x()) }) + std::max({ std::abs(lo.y()), std::abs(hi.y()) }) + r_in) / std::cos(half);
        std::vector<Vec2d> dirs;
        for (int k = 0; k < n; ++ k)
            dirs.emplace_back(std::cos((2 * k - 1) * half), std::sin((2 * k - 1) * half));
        std::vector<Vec2d> middle;
        for (const Vec2d &d : dirs)
            middle.emplace_back(r_in * d);
        add(middle, 0.25 * M_PI);
        for (int k = 0; k < n; ++ k) {
            const Vec2d &d0 = dirs[k];
            const Vec2d &d1 = dirs[(k + 1) % n];
            add({ r_in * d0, r_out * d0, r_out * d1, r_in * d1 }, k % 2 == 0 ? (2 * k - 1) * half : 2. * k * half + 0.5 * M_PI);
        }
        break;
    }
    case ipVoronoi:
    {
        // Voronoi cells of one random point per square of a grid.
        const double a = std::max(tile_size, 6. * line_spacing);
        auto site = [a](int64_t i, int64_t j) {
            return Vec2d((double(i) + 0.1 + 0.8 * cell_random(i, j, 1)) * a, (double(j) + 0.1 + 0.8 * cell_random(i, j, 2)) * a);
        };
        for (int64_t j = index(lo.y(), a) - 2; j <= index(hi.y(), a) + 2; ++ j)
            for (int64_t i = index(lo.x(), a) - 2; i <= index(hi.x(), a) + 2; ++ i) {
                const Vec2d s = site(i, j);
                std::vector<Vec2d> cell { s + Vec2d(-3. * a, -3. * a), s + Vec2d(3. * a, -3. * a), s + Vec2d(3. * a, 3. * a), s + Vec2d(-3. * a, 3. * a) };
                for (int64_t dj = -3; dj <= 3; ++ dj)
                    for (int64_t di = -3; di <= 3; ++ di)
                        if (di != 0 || dj != 0)
                            cell = clip_closer(cell, s, site(i + di, j + dj));
                // 5 directions 36 degrees apart, always different for the 8 squares around, +- 8 degrees so they don't look regular.
                const double degrees = 36. * double(positive_mod(i + 2 * j, 5)) + 16. * (cell_random(i, j, 3) - 0.5);
                add(cell, degrees * M_PI / 180.);
            }
        break;
    }
    case ipFishScales:
    {
        // Circles on staggered rows half a radius apart, each covered by the circles of the rows below it.
        const double r  = std::max(6., std::round(tile_size / line_spacing)) * line_spacing;
        const double dy = 0.5 * r;
        const int    n  = circle_points(r);
        auto center_of = [r, dy](int64_t i, int64_t j) { return Vec2d((2. * double(i) + double(positive_mod(j, 2))) * r, double(j) * dy); };
        auto to_bed    = [&](const Vec2d &p) { return Point(center + scaled<coord_t>(Vec2d(cos_a * p.x() - sin_a * p.y(), sin_a * p.x() + cos_a * p.y()))); };
        auto circle    = [&](int64_t i, int64_t j) {
            Polygon out;
            const Vec2d c = center_of(i, j);
            for (int k = 0; k < n; ++ k)
                out.points.emplace_back(to_bed(c + r * Vec2d(std::cos(2. * M_PI * k / n), std::sin(2. * M_PI * k / n))));
            return out;
        };
        for (int64_t j = index(lo.y(), dy) - 3; j <= index(hi.y(), dy) + 3; ++ j)
            for (int64_t i = index(lo.x(), 2. * r) - 1; i <= index(hi.x(), 2. * r) + 2; ++ i) {
                const Polygon scale_circle = circle(i, j);
                if (! get_extents(scale_circle).overlap(bbox))
                    continue;
                Polygons covering;
                for (int64_t dj = -4; dj < 0; ++ dj)
                    for (int64_t di = -1; di <= 1; ++ di)
                        if ((center_of(i + di, j + dj) - center_of(i, j)).norm() < 2. * r)
                            covering.emplace_back(circle(i + di, j + dj));
                for (Polygon &polygon : diff(Polygons{ scale_circle }, covering))
                    if (polygon.is_counter_clockwise() && get_extents(polygon).overlap(bbox))
                        tiles.push_back({ std::move(polygon), 0.f, true, to_bed(center_of(i, j)) });
            }
        break;
    }
    case ipPenrose:
    {
        // Penrose tiling: wide and narrow diamonds around a star, never repeating. tile_size is the length of a wide one.
        const double golden = 0.5 * (1. + std::sqrt(5.));
        // The narrow ones are 0.59 of the side of a diamond wide: 4 lines or more.
        const double side   = std::max(tile_size / golden, 7. * line_spacing);
        // Half of a diamond, its sides are a - b and a - c. The other half is mirrored at b - c.
        struct Half { bool wide; Vec2d a, b, c; };
        // Ten large halves around the center are split into smaller ones again and again. Always the same number of times, else the tiles
        // would depend on the size of bbox: the star at the center only repeats every 4 steps. They reach 28 m or more.
        constexpr int     steps  = 20;
        const double      radius = side * std::pow(golden, steps);
        std::vector<Half> halves;
        for (int i = 0; i < 10; ++ i) {
            const double a = (0.5 + 0.2 * i) * M_PI;
            Vec2d b = radius * Vec2d(std::cos(a), std::sin(a));
            Vec2d c = radius * Vec2d(std::cos(a + 0.2 * M_PI), std::sin(a + 0.2 * M_PI));
            if (i % 2 == 0)
                std::swap(b, c);
            halves.push_back({ false, Vec2d(0., 0.), b, c });
        }
        // Only the ones reaching bbox are kept, with the other half of their diamond.
        const Vec2d keep_min = lo - Vec2d(2. * side, 2. * side);
        const Vec2d keep_max = hi + Vec2d(2. * side, 2. * side);
        for (int step = 0; step < steps; ++ step) {
            std::vector<Half> smaller;
            auto add_half = [&](bool wide, const Vec2d &a, const Vec2d &b, const Vec2d &c) {
                const Vec2d half_min = a.cwiseMin(b).cwiseMin(c);
                const Vec2d half_max = a.cwiseMax(b).cwiseMax(c);
                if (half_min.x() < keep_max.x() && half_min.y() < keep_max.y() && half_max.x() > keep_min.x() && half_max.y() > keep_min.y())
                    smaller.push_back({ wide, a, b, c });
            };
            for (const Half &h : halves)
                if (h.wide) {
                    const Vec2d p = h.b + (h.a - h.b) / golden;
                    const Vec2d q = h.b + (h.c - h.b) / golden;
                    add_half(true,  q, h.c, h.a);
                    add_half(true,  p, q, h.b);
                    add_half(false, q, p, h.a);
                } else {
                    const Vec2d p = h.a + (h.b - h.a) / golden;
                    add_half(false, h.c, p, h.b);
                    add_half(true,  p, h.c, h.a);
                }
            halves = std::move(smaller);
        }
        for (const Half &h : halves)
            // Of the two halves of a diamond only the one with its corners counterclockwise.
            if (cross2(Vec2d(h.b - h.a), Vec2d(h.c - h.a)) > 0.) {
                // The lines run across the diamond: 10 directions, 18 degrees apart. Diamonds of the same direction are filled the same way round.
                const Vec2d   v         = h.c - h.b;
                const int64_t direction = std::llround(10. * std::atan2(v.y(), v.x()) / M_PI) + (h.wide ? 5 : 0);
                add({ h.a, h.b, h.b + h.c - h.a, h.c }, 0.1 * M_PI * double(positive_mod(direction, 10)));
            }
        break;
    }
    default:
        assert(false);
        break;
    }
    return tiles;
}

Polylines FillTiled::fill_surface(const Surface *surface, const FillParams &params)
{
    if (this->perimeter_margin > 0.) {
        const double margin = this->perimeter_margin;
        this->perimeter_margin = 0.;
        std::vector<coordf_t> spacings;
        Polylines             polylines;
        for (ExPolygon &expolygon : offset_ex(surface->expolygon, float(scale_(margin)))) {
            const Surface grown(*surface, std::move(expolygon));
            append(polylines, this->fill_surface(&grown, params));
            append(spacings, m_polyline_spacings);
        }
        m_polyline_spacings    = std::move(spacings);
        this->perimeter_margin = margin;
        return polylines;
    }
    m_polyline_spacings.clear();
    const coordf_t line_spacing        = this->spacing;
    const double   line_spacing_scaled = scale_(line_spacing);
    // Narrower than 2.5 lines: the whole tile is merged. Narrower than 1.5 lines: the narrow part of a tile is merged.
    // Half of the outline on both sides of a tile takes the place of one line.
    const double   narrow_tile         = (this->outline ? 1.75 : 1.25) * line_spacing_scaled;
    const double   narrow_part         = (this->outline ? 1.25 : 0.75) * line_spacing_scaled;

    // _infill_direction() returns the normal of the lines.
    const std::pair<float, Point> direction = this->_infill_direction(surface);
    const std::vector<Tile> tiles = make_tiles(m_pattern, this->tile_size, line_spacing, get_extents(surface->expolygon), direction.second, double(direction.first) - 0.5 * M_PI);

    std::vector<Piece> pieces;
    for (const Tile &tile : tiles) {
        // Only the part of a complex outline around the tile is worth clipping.
        BoundingBox tile_bbox = get_extents(tile.polygon);
        tile_bbox.offset(SCALED_EPSILON);
        const Polygons outline = ClipperUtils::clip_clipper_polygons_with_subject_bbox(surface->expolygon, tile_bbox);
        if (outline.empty())
            continue;
        for (ExPolygon &part : intersection_ex(Polygons{ tile.polygon }, outline)) {
            if (opening_ex(ExPolygons{ part }, float(narrow_tile)).empty()) {
                pieces.emplace_back(ExPolygons{ std::move(part) }, tile, true);
                continue;
            }
            ExPolygons tails;
            // Grown a bit more than shrunk: hairlines along the borders would join the corners of a tile into a single tail.
            for (ExPolygon &tail : diff_ex(part, offset_ex(offset_ex(part, - float(narrow_part)), float(narrow_part + SCALED_EPSILON))))
                // Otherwise just a corner.
                if (tail.area() > 4. * line_spacing_scaled * line_spacing_scaled)
                    tails.emplace_back(std::move(tail));
            if (tails.empty())
                pieces.emplace_back(ExPolygons{ std::move(part) }, tile, false);
            else {
                pieces.emplace_back(diff_ex(part, tails), tile, false);
                for (ExPolygon &tail : tails)
                    pieces.emplace_back(ExPolygons{ std::move(tail) }, tile, true);
            }
        }
    }
    merge_narrow_pieces(pieces, line_spacing_scaled, narrow_tile);

    FillParams params_tile = params;
    params_tile.monotonic   = true;
    // The spacing is fitted here.
    params_tile.dont_adjust = true;

    struct FilledTile {
        std::vector<FilledPart> parts;
        // Borders with other tiles, where the outline is printed.
        Polylines               borders;

        const Point& first_point() const { return parts.empty() ? borders.front().first_point() : parts.front().polylines.front().first_point(); }
    };
    std::vector<FilledTile> filled;
    // The tiles have no perimeter to cover the gaps between the line ends at a slanted border: connect the lines along it.
    const coord_t link_max_length_surface = this->link_max_length;
    this->link_max_length *= 3;
    const coordf_t overlap_original   = this->overlap;
    // A bit of overlap, else the lines half a spacing from the border are lost by rounding.
    const coordf_t overlap_surface = overlap_original + 0.002 * line_spacing;
    this->overlap = overlap_surface;
    // Lines of the outline are kept half a spacing from the outline of the surface, as the ends of the other lines. This also drops the
    // borders along the outline of the surface.
    const ExPolygons outline_area  = this->outline ? offset_ex(surface->expolygon, float(scale_(overlap_original) - 0.5 * line_spacing_scaled)) : ExPolygons();
    const double     outline_width = line_spacing_scaled + scale_(params.layer_height) * (1. - 0.25 * M_PI);
    for (const Piece &piece : pieces)
        for (const ExPolygon &tile_expolygon : piece.expolygons) {
            FilledTile tile;
            ExPolygons parts;
            float      angle = piece.angle;
            if (this->outline) {
                BoundingBox tile_bbox = get_extents(tile_expolygon);
                tile_bbox.offset(SCALED_EPSILON);
                tile.borders = clip_borders(to_lines(tile_expolygon), ClipperUtils::clip_clipper_polygons_with_subject_bbox(outline_area, tile_bbox), true);
                if (! piece.arcs)
                    angle += float(turn_to_outline(tile.borders, double(direction.first) + angle, line_spacing_scaled));
                parts = inside_outline(tile_expolygon, tile.borders, piece, double(direction.first) + angle, line_spacing_scaled, outline_width, scale_(this->outline_margin));
            } else if (this->outline_margin > 0.)
                parts = intersection_ex(offset_ex(tile_expolygon, float(scale_(0.5 * this->outline_margin))), surface->expolygon);
            else
                parts.emplace_back(tile_expolygon);
            for (const ExPolygon &expolygon : parts) {
                Surface        tile_surface(*surface, expolygon);
                const double   normal = double(direction.first) + angle;
                const LineGrid grid   = fit_lines(expolygon, normal, line_spacing, this->overlap);
                // fill_surface_by_lines() places the lines relative to the center of the object.
                const double   shift  = unscaled<double>(direction.second.cast<double>().dot(Vec2d(std::cos(normal), std::sin(normal))) - grid.border);
                Polylines      polylines;
                auto           fill_tile = [&]() {
                    polylines.clear();
                    if (piece.arcs) {
                        this->spacing = line_spacing;
                        polylines     = fill_by_arcs(expolygon, piece.center, double(direction.first) - 0.5 * M_PI, line_spacing_scaled, scale_(this->overlap), this->outline ? 1. : 0.5);
                        return;
                    }
                    this->spacing = grid.spacing;
                    if (! this->fill_surface_by_lines(&tile_surface, params_tile, angle, float(shift), polylines))
                        BOOST_LOG_TRIVIAL(error) << "FillTiled::fill_surface() failed to fill a region.";
                    polylines.erase(std::remove_if(polylines.begin(), polylines.end(), [](const Polyline &p) { return p.size() < 2; }), polylines.end());
                };
                fill_tile();
                // The lines end too early at borders slanted to them. Let them overlap the border as much as needed to print the area
                // of the tile, by a quarter of a line at most.
                const double tile_area = expolygon.area();
                const double perimeter = total_length(to_polygons(expolygon));
                auto missing = [&]() { return tile_area - total_length(polylines) * scale_(this->spacing); };
                double best_missing = missing();
                if (best_missing > 0.005 * tile_area) {
                    Polylines best         = polylines;
                    coordf_t  best_spacing = this->spacing;
                    const double missing0  = best_missing;
                    double extra           = std::min(0.25 * line_spacing, unscaled<double>(missing0 / perimeter));
                    // The second time interpolated: connecting more lines at the border can print more than the overlap alone.
                    for (int i = 0; i < 2; ++ i) {
                        this->overlap = overlap_surface + extra;
                        fill_tile();
                        const double missing_now = missing();
                        if (std::abs(missing_now) < std::abs(best_missing)) {
                            best_missing = missing_now;
                            best         = polylines;
                            best_spacing = this->spacing;
                        }
                        if (missing_now > -0.005 * tile_area)
                            break;
                        extra *= missing0 / (missing0 - missing_now);
                    }
                    this->overlap = overlap_surface;
                    this->spacing = best_spacing;
                    polylines     = std::move(best);
                }
                if (this->thick_corners)
                    append_with_thick_turns(tile.parts, polylines, piece, normal, this->spacing);
                else if (! polylines.empty())
                    tile.parts.push_back({ std::move(polylines), this->spacing });
            }
            if (! tile.parts.empty() || ! tile.borders.empty())
                filled.emplace_back(std::move(tile));
        }
    this->spacing         = line_spacing;
    this->link_max_length = link_max_length_surface;
    this->overlap         = overlap_original;

    // Tile after tile, the next one starting closest to the end of the last one. The tiles are never filled backwards: tiles of
    // the same direction would reflect the light differently.
    Polylines polylines_out;
    if (filled.empty())
        return polylines_out;
    Point last = get_extents(surface->expolygon).min;
    // The outline around each tile is printed before its lines, except for the parts printed with its neighbors.
    std::vector<std::pair<Polyline, BoundingBox>> outline_printed;
    auto print_outline = [&](const Polylines &borders, const Point *next) {
        BoundingBox bbox = get_extents(borders);
        bbox.offset(line_spacing_scaled);
        Polylines printed;
        for (const auto &[line, line_bbox] : outline_printed)
            if (line_bbox.overlap(bbox))
                printed.emplace_back(line);
        // Ends touching the side of another line, not overlapping it.
        Polylines lines = printed.empty() ? borders : clip_borders(to_lines(borders), offset(printed, float(0.5 * line_spacing_scaled)), false);
        lines.erase(std::remove_if(lines.begin(), lines.end(), [&](const Polyline &p) { return p.length() < line_spacing_scaled; }), lines.end());
        while (! lines.empty()) {
            size_t best    = 0;
            size_t start   = 0;
            double best_d2 = std::numeric_limits<double>::max();
            for (size_t i = 0; i < lines.size(); ++ i) {
                // A closed line may start at any of its points.
                const bool closed = lines[i].first_point() == lines[i].last_point();
                // The last one ends where the lines of the tile start, if possible: no retraction and wipe at the corner.
                const bool   to_next = next != nullptr && lines.size() == 1;
                const Point &target  = to_next ? *next : last;
                for (size_t j = 0; j < lines[i].size(); j += closed ? 1 : lines[i].size() - 1)
                    if (const double d2 = ((to_next && ! closed ? lines[i].points[lines[i].size() - 1 - j] : lines[i].points[j]) - target).cast<double>().squaredNorm(); d2 < best_d2) {
                        best_d2 = d2;
                        best    = i;
                        start   = j;
                    }
            }
            Polyline line = std::move(lines[best]);
            lines.erase(lines.begin() + best);
            if (line.first_point() == line.last_point()) {
                line.points.pop_back();
                std::rotate(line.points.begin(), line.points.begin() + start % line.points.size(), line.points.end());
                line.points.emplace_back(line.points.front());
            } else if (start > 0)
                line.reverse();
            last = line.last_point();
            if (this->thick_corners)
                extend_to_lines(line, printed, line_spacing_scaled);
            outline_printed.emplace_back(line, get_extents(line));
            if (this->thick_corners)
                for (FilledPart &part : thick_outline_corners(line, line_spacing)) {
                    m_polyline_spacings.emplace_back(part.spacing);
                    append(polylines_out, std::move(part.polylines));
                }
            else {
                m_polyline_spacings.emplace_back(line_spacing);
                polylines_out.emplace_back(std::move(line));
            }
        }
    };
    for (size_t n_left = filled.size(); n_left > 0; -- n_left) {
        size_t best    = 0;
        double best_d2 = std::numeric_limits<double>::max();
        for (size_t i = 0; i < n_left; ++ i)
            if (const double d2 = (filled[i].first_point() - last).cast<double>().squaredNorm(); d2 < best_d2) {
                best_d2 = d2;
                best    = i;
            }
        FilledTile &tile = filled[best];
        if (! tile.borders.empty())
            print_outline(tile.borders, tile.parts.empty() ? nullptr : &tile.first_point());
        for (FilledPart &part : tile.parts) {
            last = part.polylines.back().last_point();
            m_polyline_spacings.insert(m_polyline_spacings.end(), part.polylines.size(), part.spacing);
            append(polylines_out, std::move(part.polylines));
        }
        if (best + 1 != n_left)
            std::swap(tile, filled[n_left - 1]);
    }
    if (this->thick_corners)
        limit_plastic(polylines_out, m_polyline_spacings, surface->expolygon, line_spacing, params.layer_height,
            // The shallow angles of these leave more holes: only the worst spots.
            m_pattern == ipVoronoi || m_pattern == ipSunburst ? 1.55 : 1.35);
    return polylines_out;
}

} // namespace Slic3r
