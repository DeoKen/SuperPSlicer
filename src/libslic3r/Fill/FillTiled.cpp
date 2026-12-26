///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
///|/
#include "FillTiled.hpp"

#include <algorithm>
#include <cmath>
#include <cassert>
#include <cstdint>
#include <limits>
#include <map>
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
double outline_overlap(const double angle_sin, const double spacing, const double width)
{
    // Parallel, the same limit as in fit_lines().
    if (angle_sin < 0.035)
        return 0.;
    const double corners = 0.5 * std::sqrt(std::max(0., width * width - spacing * spacing));
    const double overlap = 0.5 * spacing - corners - 0.5 * (width - spacing);
    // The triangles are larger where the lines are slanted to the border. Limited, as only every second pair of lines leaves one: what is
    // left of them is about as small as at the perimeters.
    return std::clamp(overlap / angle_sin, 0., 0.35 * spacing);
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
ExPolygons inside_outline(const ExPolygon &expolygon, const Polylines &borders, const Piece &piece, const double normal, const double spacing, const double width)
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
            const double overlap = outline_overlap(std::abs(across.dot(v)) / length, spacing, width);
            segments[int64_t(std::lround(100. * overlap / spacing))].emplace_back(border.points[i - 1], border.points[i]);
        }
    Polygons outline;
    for (const auto &[overlap, lines] : segments)
        append(outline, offset(lines, float((0.5 - 0.01 * double(overlap)) * spacing), ClipperLib::jtSquare, 0., ClipperLib::etOpenSquare));
    return diff_ex(ExPolygons{ expolygon }, outline);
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

    struct FilledPart {
        Polylines polylines;
        coordf_t  spacing;
    };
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
                parts = inside_outline(tile_expolygon, tile.borders, piece, double(direction.first) + angle, line_spacing_scaled, outline_width);
            } else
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
                if (! polylines.empty())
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
            outline_printed.emplace_back(line, get_extents(line));
            m_polyline_spacings.emplace_back(line_spacing);
            polylines_out.emplace_back(std::move(line));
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
    return polylines_out;
}

} // namespace Slic3r
