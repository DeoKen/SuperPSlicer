#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <map>
#include <memory>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>

#include "libslic3r/libslic3r.h"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/Config.hpp"
#include "libslic3r/Fill/FillTiled.hpp"
#include "libslic3r/GCodeReader.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/Surface.hpp"
#include "test_data.hpp"

using namespace Slic3r;
using namespace Slic3r::Test;

// Solid infill in tiles: basketweave, herringbone, tumblingblocks, sunburst, voronoi, fishscales, penrose. And the Fermat spiral.

namespace {

constexpr double line_spacing = 0.45;

const std::vector<std::pair<std::string, InfillPattern>> patterns {
    { "basketweave", ipBasketWeave }, { "herringbone", ipHerringbone }, { "tumblingblocks", ipTumblingBlocks },
    { "sunburst", ipSunburst }, { "voronoi", ipVoronoi }, { "fishscales", ipFishScales }, { "penrose", ipPenrose }
};

ExPolygon rectangle(double x, double y, double w, double h)
{
    return ExPolygon(Polygon::new_scale({ { x, y }, { x + w, y }, { x + w, y + h }, { x, y + h } }));
}

ExPolygon circle(double radius, int n, bool hole = false)
{
    Polygon out;
    for (int i = 0; i < n; ++ i)
        out.points.emplace_back(Point::new_scale(radius * std::cos(2. * M_PI * i / n), radius * std::sin(2. * M_PI * i / n)));
    if (hole)
        out.reverse();
    return ExPolygon(out);
}

// Outlines cutting the tiles in different ways: straight, round with a hole, narrow and slightly slanted to the tiles.
std::vector<std::pair<std::string, ExPolygon>> shapes()
{
    ExPolygon ring = circle(25., 180);
    ring.holes.emplace_back(circle(8., 90, true).contour);
    ExPolygon slanted = rectangle(-30., -7., 60., 14.);
    slanted.rotate(0.02);
    return { { "rectangle", rectangle(-31.3, -20.2, 60., 43.7) }, { "plate", rectangle(-30.8, -20.8, 61.6, 41.6) }, { "ring", ring }, { "slanted strip", slanted } };
}

struct Filled {
    Polylines             polylines;
    std::vector<coordf_t> spacings;

    // Area printed, counting overlaps twice, mm2.
    double printed() const
    {
        double out = 0.;
        for (size_t i = 0; i < polylines.size(); ++ i)
            out += unscaled<double>(polylines[i].length()) * spacings[i];
        return out;
    }
    // Printed by lines as wide as their spacing.
    Polygons covered() const
    {
        Polygons out;
        for (size_t i = 0; i < polylines.size(); ++ i)
            append(out, offset(polylines[i], float(scale_(0.5 * spacings[i])), ClipperLib::jtSquare));
        return union_(out);
    }
};

Filled fill(InfillPattern pattern, const ExPolygon &expolygon, double tile_size, size_t layer_id = 0)
{
    std::unique_ptr<Fill> filler(Fill::new_from_type(pattern));
    filler->set_bounding_box(BoundingBox(Point::new_scale(-40., -40.), Point::new_scale(40., 40.)));
    filler->angle           = 0.f;
    filler->spacing         = line_spacing;
    filler->layer_id        = layer_id;
    filler->link_max_length = coord_t(scale_(3. * line_spacing));
    if (auto *tiled = dynamic_cast<FillTiled*>(filler.get()))
        tiled->tile_size = tile_size;
    FillParams params;
    params.density     = 1.f;
    params.dont_adjust = false;
    Surface surface(stTop, expolygon);
    Filled out;
    out.polylines = filler->fill_surface(&surface, params);
    if (const std::vector<coordf_t> *spacings = filler->polyline_spacings())
        out.spacings = *spacings;
    else
        out.spacings.assign(out.polylines.size(), filler->spacing);
    return out;
}

// Lines of 0.2 mm layers, with or without the outline of the tiles.
Filled fill_tiles(InfillPattern pattern, const ExPolygon &expolygon, double tile_size, bool outline, double layer_height = 0.2)
{
    FillTiled filler(pattern);
    filler.set_bounding_box(BoundingBox(Point::new_scale(-40., -40.), Point::new_scale(40., 40.)));
    filler.angle           = 0.f;
    filler.spacing         = line_spacing;
    filler.layer_id        = 0;
    filler.link_max_length = coord_t(scale_(3. * line_spacing));
    filler.tile_size       = tile_size;
    filler.outline         = outline;
    FillParams params;
    params.density      = 1.f;
    params.dont_adjust  = false;
    params.layer_height = float(layer_height);
    Surface surface(stTop, expolygon);
    Filled out;
    out.polylines = filler.fill_surface(&surface, params);
    out.spacings  = *filler.polyline_spacings();
    return out;
}

double mm2(double scaled_area) { return scaled_area * SCALING_FACTOR * SCALING_FACTOR; }

// Line printed in one go. Its pieces of different width each start where the last one ends.
struct JoinedLine {
    Points   points;
    // mm
    double   length { 0. };
    // Printed, mm2
    double   printed { 0. };
    // Of its pieces, each narrower than printed by a tenth.
    Polygons covered;

    // Turns to one side and back within a line spacing or so, as where a line crosses over to the loop next to it.
    size_t jogs() const
    {
        size_t out = 0;
        double at = 0., last_at = -1.;
        int    last_side = 0;
        this->for_each_turn([&](double length, double angle) {
            at += length;
            if (std::abs(angle) < 0.7)
                return;
            const int side = angle > 0. ? 1 : -1;
            if (side == - last_side && at - last_at > 0.5 * line_spacing && at - last_at < 1.6 * line_spacing) {
                ++ out;
                last_side = 0;
            } else
                last_side = side;
            last_at = at;
        });
        return out;
    }
    size_t corners() const
    {
        size_t out = 0;
        this->for_each_turn([&out](double, double angle) { out += std::abs(angle) > 0.5; });
        return out;
    }

private:
    // Length of the line (mm) before and angle of the turn at each of the points.
    template<typename Fn> void for_each_turn(const Fn &fn) const
    {
        for (size_t i = 1; i + 1 < points.size(); ++ i) {
            const Vec2d a = (points[i] - points[i - 1]).cast<double>();
            const Vec2d b = (points[i + 1] - points[i]).cast<double>();
            fn(unscaled<double>(a.norm()), std::atan2(cross2(a, b), a.dot(b)));
        }
    }
};

std::vector<JoinedLine> joined_lines(const Filled &filled)
{
    std::vector<JoinedLine> out;
    for (size_t i = 0; i < filled.polylines.size(); ++ i) {
        const Polyline &piece = filled.polylines[i];
        if (out.empty() || out.back().points.back() != piece.first_point())
            out.emplace_back();
        JoinedLine  &line   = out.back();
        const double length = unscaled<double>(piece.length());
        line.points.insert(line.points.end(), piece.points.begin() + (line.points.empty() ? 0 : 1), piece.points.end());
        line.length  += length;
        line.printed += length * filled.spacings[i];
        append(line.covered, offset(piece, float(scale_(0.45 * filled.spacings[i]))));
    }
    return out;
}

const JoinedLine& longest_line(const std::vector<JoinedLine> &lines)
{
    return *std::max_element(lines.begin(), lines.end(), [](const JoinedLine &l, const JoinedLine &r) { return l.length < r.length; });
}

double total_length(const std::vector<JoinedLine> &lines)
{
    return std::accumulate(lines.begin(), lines.end(), 0., [](double sum, const JoinedLine &line) { return sum + line.length; });
}

// With inner corners, splitting in two or without corners.
std::vector<std::pair<std::string, ExPolygon>> more_shapes()
{
    return {
        { "L", ExPolygon(Polygon::new_scale({ { -20., -20. }, { 20., -20. }, { 20., -5. }, { 0., -5. }, { 0., 25. }, { -20., 25. } })) },
        { "dumbbell", ExPolygon(Polygon::new_scale({ { -30., -12. }, { -8., -12. }, { -8., -4. }, { 8., -4. }, { 8., -12. }, { 30., -12. },
                                                     { 30., 12. }, { 8., 12. }, { 8., 4. }, { -8., 4. }, { -8., 12. }, { -30., 12. } })) },
        { "circle", circle(20., 180) }
    };
}

} // namespace

TEST_CASE("Tiled infill: the tiles cover the plane once", "[TiledInfill]") {
    const BoundingBox bbox(Point::new_scale(-50., -30.), Point::new_scale(45., 35.));
    const Polygons    area_to_cover { bbox.polygon() };
    for (const auto &[name, pattern] : patterns)
        for (double tile_size : { 3., 12., 40. })
            for (double rotation : { 0., 0.7 }) {
                INFO(name << " " << tile_size << " mm, rotation " << rotation);
                Polygons all;
                double   sum = 0.;
                for (const FillTiled::Tile &tile : FillTiled::make_tiles(pattern, tile_size, line_spacing, bbox, Point::new_scale(3., -2.), rotation)) {
                    const Polygons clipped = intersection(Polygons{ tile.polygon }, area_to_cover);
                    sum += area(clipped);
                    append(all, clipped);
                }
                const double expected = area(area_to_cover);
                CHECK(std::abs(area(union_(all)) / expected - 1.) < 1e-4);
                // No overlaps.
                CHECK(std::abs(sum / expected - 1.) < 1e-4);
            }
}

TEST_CASE("Tiled infill: the tiles don't depend on the size of the surface", "[TiledInfill]") {
    // Else they would not line up between the layers.
    const Point       center = Point::new_scale(3., -2.);
    const BoundingBox small_box(Point::new_scale(-12., -9.), Point::new_scale(14., 11.));
    for (const auto &[name, pattern] : patterns)
        for (double tile_size : { 5., 12. }) {
            const std::vector<FillTiled::Tile> small_tiles = FillTiled::make_tiles(pattern, tile_size, line_spacing, small_box, center, 0.7);
            for (double size : { 30., 50., 90., 160., 350. }) {
                const BoundingBox large_box(Point::new_scale(-0.4 * size, -0.5 * size), Point::new_scale(0.5 * size, 0.6 * size));
                const std::vector<FillTiled::Tile> large_tiles = FillTiled::make_tiles(pattern, tile_size, line_spacing, large_box, center, 0.7);
                // Filled the same way, mm2.
                double same = 0.;
                for (const FillTiled::Tile &tile : small_tiles) {
                    const Polygons    inside      = intersection(Polygons{ tile.polygon }, Polygons{ small_box.polygon() });
                    const BoundingBox inside_bbox = get_extents(inside);
                    for (const FillTiled::Tile &other : large_tiles)
                        if (other.angle == tile.angle && other.arcs == tile.arcs && other.center == tile.center && get_extents(other.polygon).overlap(inside_bbox))
                            same += mm2(area(intersection(inside, Polygons{ other.polygon })));
                }
                INFO(name << " " << tile_size << " mm, surface of " << size << " mm: " << same << " mm2 the same");
                CHECK(std::abs(same / mm2(area(Polygons{ small_box.polygon() })) - 1.) < 1e-4);
            }
        }
}

TEST_CASE("Tiled infill: Penrose diamonds", "[TiledInfill]") {
    const double golden    = 0.5 * (1. + std::sqrt(5.));
    const double tile_size = 12.;
    const double side      = tile_size / golden;
    struct Diamond { Vec2d center; double angle; };
    // By the middle of their sides, in 0.01 mm.
    std::map<std::pair<int, int>, std::vector<Diamond>> by_side;
    size_t wide = 0, narrow = 0;
    std::map<int, size_t> directions;
    for (const FillTiled::Tile &tile : FillTiled::make_tiles(ipPenrose, tile_size, line_spacing, BoundingBox(Point::new_scale(-100., -100.), Point::new_scale(100., 100.)), Point(0, 0), 0.)) {
        REQUIRE(tile.polygon.size() == 4);
        std::vector<Vec2d> p;
        for (const Point &point : tile.polygon.points)
            p.emplace_back(unscaled<double>(point));
        for (int i = 0; i < 4; ++ i) {
            CHECK(std::abs((p[(i + 1) % 4] - p[i]).norm() - side) < 1e-4);
            const Vec2d middle = 0.5 * (p[(i + 1) % 4] + p[i]);
            by_side[{ int(std::lround(100. * middle.x())), int(std::lround(100. * middle.y())) }].push_back({ 0.25 * (p[0] + p[1] + p[2] + p[3]), tile.angle });
        }
        const Vec2d  d0       = p[2] - p[0];
        const Vec2d  d1       = p[3] - p[1];
        const Vec2d  diagonal = d0.norm() > d1.norm() ? d0 : d1;
        // The tile size is the length of the wide ones.
        const bool   is_wide  = std::abs(diagonal.norm() - tile_size) < 1e-4;
        CHECK((is_wide || std::abs(diagonal.norm() - 2. * side * std::cos(0.1 * M_PI)) < 1e-4));
        ++ (is_wide ? wide : narrow);
        // The lines run across the diamond.
        CHECK(std::abs(diagonal.normalized().dot(Vec2d(std::cos(tile.angle), std::sin(tile.angle)))) < 1e-4);
        ++ directions[int(std::lround(tile.angle * 180. / M_PI))];
    }
    INFO(wide << " wide, " << narrow << " narrow");
    CHECK(std::abs(double(wide) / double(narrow) - golden) < 0.05);
    CHECK(directions.size() == 10);
    for (int degrees = 0; degrees < 180; degrees += 18)
        CHECK(directions[degrees] > (wide + narrow) / 20);
    // Neighbors never have the same direction.
    size_t pairs = 0;
    for (const auto &[position, diamonds] : by_side) {
        CHECK(diamonds.size() <= 2);
        if (diamonds.size() == 2) {
            ++ pairs;
            CHECK(std::abs(std::remainder(diamonds[0].angle - diamonds[1].angle, M_PI)) > 0.3);
        }
    }
    CHECK(pairs > 1000);
}

TEST_CASE("Tiled infill: filled as completely as monotonic", "[TiledInfill]") {
    for (const auto &[shape_name, shape] : shapes()) {
        const Filled monotonic      = fill(ipMonotonic, shape, 0.);
        const double shape_area     = mm2(shape.area());
        const double mono_printed   = monotonic.printed() / shape_area;
        const double mono_uncovered = mm2(area(diff(to_polygons(shape), monotonic.covered()))) / shape_area;
        for (const auto &[name, pattern] : patterns)
            for (double tile_size : { 5., 12. }) {
                const Filled tiled     = fill(pattern, shape, tile_size);
                const double printed   = tiled.printed() / shape_area;
                const Polygons covered = tiled.covered();
                const Polygons holes   = diff(to_polygons(shape), covered);
                const double uncovered = mm2(area(holes)) / shape_area;
                // Square line ends reach up to 0.21 of a spacing over a slanted outline, plus the overlap of 0.25 at most.
                // Gaps wider than half a line.
                const ExPolygons wide  = opening_ex(union_ex(holes), float(scale_(0.25 * line_spacing)));
                const double gaps      = mm2(area(wide));
                // A missing line is one long gap, it hardly shows in the sums.
                double largest_gap     = 0.;
                Vec2d  gap_min(0., 0.), gap_max(0., 0.);
                for (const ExPolygon &gap : wide)
                    if (const double a = mm2(gap.area()); a > largest_gap) {
                        largest_gap = a;
                        gap_min     = unscaled<double>(get_extents(gap).min);
                        gap_max     = unscaled<double>(get_extents(gap).max);
                    }
                const double outside   = mm2(area(diff(covered, offset(shape, float(scale_(0.5 * line_spacing))))));
                INFO(shape_name << " " << name << " " << tile_size << " mm: printed " << printed << " (monotonic " << mono_printed << "), uncovered "
                     << uncovered << " (monotonic " << mono_uncovered << "), gaps " << gaps << " mm2, largest " << largest_gap << " mm2 at x " << gap_min.x() << " to " << gap_max.x() << " y " << gap_min.y() << " to " << gap_max.y() << ", outside " << outside << " mm2, " << tiled.polylines.size() << " lines");
                if (std::getenv("PS_TILED_REPORT"))
                    WARN("report");
                if (const char *dir = std::getenv("PS_TILED_DUMP")) {
                    std::ofstream file(std::string(dir) + "/" + shape_name + "_" + name + "_" + std::to_string(int(tile_size)) + ".txt");
                    for (size_t i = 0; i < tiled.polylines.size(); ++ i) {
                        file << tiled.spacings[i];
                        for (const Point &p : tiled.polylines[i].points)
                            file << " " << unscaled<double>(p.x()) << " " << unscaled<double>(p.y());
                        file << "\n";
                    }
                }
                REQUIRE(tiled.polylines.size() == tiled.spacings.size());
                CHECK(std::abs(printed - mono_printed) < 0.03);
                // Small diamonds have the most borders.
                CHECK(uncovered < mono_uncovered + (pattern == ipPenrose && tile_size < 10. ? 0.05 : 0.03));
                CHECK(outside < 0.5);
                // Lines at a few degrees to a border leave thin triangles up to 1.3 mm2, a missing line of 5 mm about 2 mm2.
                CHECK(largest_gap < 1.5);
                for (coordf_t s : tiled.spacings)
                    CHECK((s > 0.79 * line_spacing && s < 1.21 * line_spacing));
            }
    }
}

TEST_CASE("Tiled infill: the outline closes the gaps between the tiles", "[TiledInfill]") {
    constexpr double layer_height = 0.2;
    // Lines are wider than their spacing, as in the preview.
    const double     extra_width  = layer_height * (1. - 0.25 * M_PI);
    struct Gaps { size_t count { 0 }; double total { 0. }, largest { 0. }; };
    for (const auto &[shape_name, shape] : shapes()) {
        const double     shape_area = mm2(shape.area());
        // Not at the outline of the surface, where the lines overlap the perimeters.
        const ExPolygons inside     = offset_ex(shape, - float(scale_(1.5 * line_spacing)));
        for (const auto &[name, pattern] : patterns)
            for (double tile_size : { 5., 12. }) {
                const auto gaps = [&](const Filled &filled) {
                    Polygons covered;
                    for (size_t i = 0; i < filled.polylines.size(); ++ i)
                        append(covered, offset(filled.polylines[i], float(scale_(0.5 * (filled.spacings[i] + extra_width))), ClipperLib::jtRound, scale_(0.005), ClipperLib::etOpenRound));
                    Gaps out;
                    for (const ExPolygon &gap : diff_ex(inside, union_(covered)))
                        // Visible ones.
                        if (const double a = mm2(gap.area()); a > 0.001) {
                            ++ out.count;
                            out.total  += a;
                            out.largest = std::max(out.largest, a);
                        }
                    return out;
                };
                const Filled plain         = fill_tiles(pattern, shape, tile_size, false, layer_height);
                const Filled outlined      = fill_tiles(pattern, shape, tile_size, true, layer_height);
                const Gaps   gaps_plain    = gaps(plain);
                const Gaps   gaps_outlined = gaps(outlined);
                const double more          = (outlined.printed() - plain.printed()) / shape_area;
                INFO(shape_name << " " << name << " " << tile_size << " mm: gaps " << gaps_plain.count << " -> " << gaps_outlined.count << ", " << gaps_plain.total << " -> "
                     << gaps_outlined.total << " mm2, largest " << gaps_plain.largest << " -> " << gaps_outlined.largest << " mm2, plastic + " << 100. * more << " %");
                if (std::getenv("PS_TILED_REPORT"))
                    WARN("report");
                REQUIRE(outlined.polylines.size() == outlined.spacings.size());
                // Tiles of 5 mm are only 11 lines wide, the shards among them even less.
                const bool small_tiles = tile_size < 10.;
                CHECK(gaps_outlined.total < 0.5 * gaps_plain.total);
                CHECK(gaps_outlined.largest < (small_tiles ? 0.4 : 0.2));
                // Squares and planks: nothing left.
                if (tile_size == 12. && shape_name == "rectangle" && (pattern == ipBasketWeave || pattern == ipHerringbone))
                    CHECK(gaps_outlined.count == 0);
                // The diamonds are smaller than the other tiles at the same setting: more outline.
                CHECK(more < (small_tiles ? 0.08 : 0.04) * (pattern == ipPenrose ? 2.1 : 1.));
                // Lines start in the tips of the diamonds, several of them meet at a point.
                if (pattern == ipPenrose)
                    CHECK(gaps_plain.largest < 0.5);
                CHECK(mm2(area(diff(outlined.covered(), offset(shape, float(scale_(0.5 * line_spacing)))))) < 0.5);
                CHECK(fill_tiles(pattern, shape, tile_size, true, layer_height).polylines == outlined.polylines);
            }
    }
}

TEST_CASE("Tiled infill: the outline ends where the lines of the tile start", "[TiledInfill][TileCorners]") {
    // Lines of the outline followed by the lines of a tile, and those of them ending within 1.5 mm of their start.
    size_t tiles = 0, near_start = 0;
    for (const auto &[shape_name, shape] : shapes()) {
        const Filled filled = fill_tiles(ipPenrose, shape, 12., true);
        for (size_t i = 1; i < filled.polylines.size(); ++ i)
            if (filled.spacings[i - 1] == line_spacing && filled.spacings[i] != line_spacing) {
                ++ tiles;
                near_start += (filled.polylines[i].first_point() - filled.polylines[i - 1].last_point()).cast<double>().norm() < scale_(1.5);
            }
    }
    INFO(near_start << " of " << tiles);
    REQUIRE(tiles > 50);
    CHECK(double(near_start) > 0.4 * double(tiles));
}

TEST_CASE("Decorative infill: no wipe over the first layer", "[TiledInfill][FermatSpiral][TileCorners]") {
    // Wipes over the solid infill on the first and on the other layers.
    const auto wipes = [](const std::string &pattern) {
        const std::string gcode = Test::slice({ TestMesh::cube_20x20x20 }, DynamicPrintConfig::full_print_config_with({
            { "top_fill_pattern", pattern }, { "bottom_fill_pattern", pattern }, { "solid_infill_tile_size", 6 }, { "wipe", "1" },
            { "retract_length", "2" }, { "retract_before_travel", "1" }, { "gcode_comments", 1 }
        }));
        std::pair<size_t, size_t> out { 0, 0 };
        // A wipe at the end of a layer comes after the layer change.
        size_t             layer = 0, next_layer = 0;
        bool               solid = false;
        std::istringstream stream(gcode);
        for (std::string line; std::getline(stream, line);)
            if (line.rfind(";LAYER_CHANGE", 0) == 0)
                ++ next_layer;
            else if (line.rfind(";TYPE:", 0) == 0) {
                solid = line.find("olid infill") != std::string::npos;
                layer = next_layer;
            } else if (solid && line.rfind(";WIPE_START", 0) == 0)
                ++ (layer == 1 ? out.first : out.second);
        return out;
    };
    std::vector<std::string> names { "fermatspiral" };
    for (const auto &[name, pattern] : patterns)
        names.emplace_back(name);
    for (const std::string &name : names) {
        const auto [first, others] = wipes(name);
        INFO(name << ": " << first << " wipes on the first layer, " << others << " on the others");
        CHECK(first == 0);
        CHECK(others > 0);
    }
    // The other patterns wipe as before.
    CHECK(wipes("monotonic").first > 0);
}

TEST_CASE("Tiled infill: the outline follows the borders of the tiles", "[TiledInfill]") {
    for (const auto &[name, pattern] : patterns) {
        if (pattern == ipFishScales)
            // The arcs of the lines and of the borders are rounded differently.
            continue;
        for (double tile_size : { 5., 12. })
            for (const auto &[shape_name, shape] : shapes()) {
                Lines borders;
                for (const FillTiled::Tile &tile : FillTiled::make_tiles(pattern, tile_size, line_spacing, get_extents(shape), Point(0, 0), 0.))
                    append(borders, tile.polygon.lines());
                // Up to rounding.
                const auto on_border = [&borders](const Point &p) {
                    return std::any_of(borders.begin(), borders.end(), [&p](const Line &line) { return line.distance_to(p) < scale_(0.001); });
                };
                // The edge of the surface cuts off strips and corners of the tiles, which are given to their neighbors.
                const ExPolygons inside = offset_ex(shape, - float(scale_(8.)));
                double length = 0., beside = 0., beside_inside = 0., longest = 0.;
                const Filled filled = fill_tiles(pattern, shape, tile_size, true);
                for (size_t i = 0; i < filled.polylines.size(); ++ i)
                    // The lines of the tiles have a fitted spacing and don't touch the borders.
                    if (const Points &points = filled.polylines[i].points; filled.spacings[i] == line_spacing && std::any_of(points.begin(), points.end(), on_border))
                        for (const Line &segment : filled.polylines[i].lines()) {
                            length += unscaled<double>(segment.length());
                            if (! on_border(segment.midpoint())) {
                                beside += unscaled<double>(segment.length());
                                longest = std::max(longest, unscaled<double>(segment.length()));
                                if (std::any_of(inside.begin(), inside.end(), [&segment](const ExPolygon &ex) { return ex.contains(segment.midpoint()); }))
                                    beside_inside += unscaled<double>(segment.length());
                            }
                        }
                INFO(shape_name << " " << name << " " << tile_size << " mm: outline of " << length << " mm, " << beside << " mm beside the borders, "
                     << beside_inside << " mm of it away from the edge, the longest piece " << longest << " mm");
                CHECK(length > 100.);
                // Short new borders where a strip is divided between several neighbors.
                CHECK(beside < 0.015 * length);
                CHECK(longest < 2.);
                // Some shards have parts too narrow for their lines.
                if (pattern != ipVoronoi)
                    CHECK(beside_inside == 0.);
            }
    }
}

TEST_CASE("Fermat spiral infill", "[FermatSpiral]") {
    for (const auto &[shape_name, shape] : shapes()) {
        const double  shape_area = mm2(shape.area());
        const Filled  spiral     = fill(ipFermatSpiral, shape, 0.);
        const Polygons covered   = spiral.covered();
        const ExPolygons wide    = opening_ex(diff_ex(to_polygons(shape), covered), float(scale_(0.25 * line_spacing)));
        double largest_gap = 0.;
        for (const ExPolygon &gap : wide)
            largest_gap = std::max(largest_gap, mm2(gap.area()));
        REQUIRE(spiral.polylines.size() == spiral.spacings.size());
        const std::vector<JoinedLine> lines   = joined_lines(spiral);
        const JoinedLine             &longest = longest_line(lines);
        const double                  total   = total_length(lines);
        INFO(shape_name << ": printed " << spiral.printed() / shape_area << ", largest gap " << largest_gap << " mm2, longest line " << longest.length / total
             << " of the total, " << lines.size() << " lines of " << spiral.polylines.size() << " pieces, on its own " << mm2(area(union_(longest.covered))) / longest.printed);
        if (std::getenv("PS_TILED_REPORT"))
            WARN("report");
        if (const char *dir = std::getenv("PS_TILED_DUMP")) {
            std::ofstream file(std::string(dir) + "/" + shape_name + "_fermatspiral.txt");
            for (size_t i = 0; i < spiral.polylines.size(); ++ i) {
                file << spiral.spacings[i];
                for (const Point &p : spiral.polylines[i].points)
                    file << " " << unscaled<double>(p.x()) << " " << unscaled<double>(p.y());
                file << "\n";
            }
        }
        CHECK(std::abs(spiral.printed() / shape_area - 1.) < 0.03);
        CHECK(largest_gap < 1.5);
        CHECK(mm2(area(diff(covered, offset(shape, float(scale_(0.25 * line_spacing)))))) < 0.5);
        // A ring may take one spiral from outside and one around the hole.
        CHECK(longest.length / total > (shape.holes.empty() ? 0.9 : 0.45));
        if (shape.holes.empty()) {
            // The line winds in over half of the loops and out over the others, it doesn't turn back after every loop.
            const Vec2d middle = shape.contour.centroid().cast<double>();
            double angle = 0., angle_max = 0.;
            for (size_t i = 1; i < longest.points.size(); ++ i) {
                const Vec2d a = longest.points[i - 1].cast<double>() - middle;
                const Vec2d b = longest.points[i].cast<double>() - middle;
                angle += std::atan2(cross2(a, b), a.dot(b));
                angle_max = std::max(angle_max, std::abs(angle));
            }
            const Vec2d  size  = unscaled<double>(get_extents(shape).size());
            const double loops = 0.5 * std::min(size.x(), size.y()) / line_spacing;
            INFO("turns " << angle_max / (2. * M_PI) << ", loops " << loops);
            CHECK(angle_max / (2. * M_PI) > 0.4 * loops);
        }
        // The spiral doesn't cross itself.
        CHECK(mm2(area(union_(longest.covered))) > 0.87 * longest.printed);
    }
}

TEST_CASE("Fermat spiral infill: no visible crossings between the loops", "[FermatSpiral]") {
    // The lines change from loop to loop at corners, on round surfaces gradually along a bend.
    std::vector<std::pair<std::string, ExPolygon>> outlines = shapes();
    append(outlines, more_shapes());
    // The corners aren't all 90 degrees: a triangle and a hexagon.
    outlines.emplace_back("triangle", circle(20., 3));
    outlines.emplace_back("hexagon", circle(20., 6));
    for (const auto &[name, shape] : outlines) {
        const std::vector<JoinedLine> lines = joined_lines(fill(ipFermatSpiral, shape, 0.));
        size_t                        jogs  = 0;
        for (const JoinedLine &line : lines)
            jogs += line.jogs();
        const size_t corners = longest_line(lines).corners();
        INFO(name << ": " << jogs << " jogs, " << corners << " corners in the longest line");
        // In the middle there may be some.
        CHECK(jogs <= 4);
        if (name == "circle" || name == "ring")
            CHECK(corners <= 6);
    }
}

TEST_CASE("Fermat spiral infill: outlines with inner corners, splitting in two or without corners", "[FermatSpiral]") {
    for (const auto &[name, shape] : more_shapes()) {
        const Filled                  spiral  = fill(ipFermatSpiral, shape, 0.);
        const std::vector<JoinedLine> lines   = joined_lines(spiral);
        const double                  longest = longest_line(lines).length / total_length(lines);
        double                        largest_gap = 0.;
        for (const ExPolygon &gap : opening_ex(diff_ex(to_polygons(shape), spiral.covered()), float(scale_(0.25 * line_spacing))))
            largest_gap = std::max(largest_gap, mm2(gap.area()));
        INFO(name << ": printed " << spiral.printed() / mm2(shape.area()) << ", largest gap " << largest_gap << " mm2, longest line " << longest);
        CHECK(std::abs(spiral.printed() / mm2(shape.area()) - 1.) < 0.03);
        CHECK(largest_gap < 1.5);
        CHECK(longest > 0.9);
        CHECK(fill(ipFermatSpiral, shape, 0.).polylines == spiral.polylines);
    }
}

TEST_CASE("Fermat spiral infill: no strips left empty", "[FermatSpiral]") {
    std::vector<std::pair<std::string, ExPolygon>> outlines;
    // Widths around whole numbers of lines, straight and turned.
    for (double lines : { 2., 2.0015, 2.3, 4., 4.0015, 5., 6.002 })
        for (double angle : { 0., 0.3, 1.0647 }) {
            ExPolygon strip = rectangle(-10., -0.5 * lines * line_spacing, 20., lines * line_spacing);
            strip.rotate(angle);
            outlines.emplace_back("strip of " + std::to_string(lines) + " lines, turned by " + std::to_string(angle), strip);
        }
    // Rings with many corners.
    for (double lines : { 2.0015, 6.002 }) {
        ExPolygon ring = circle(12., 120);
        ring.holes.emplace_back(circle(12. - lines * line_spacing, 360, true).contour);
        outlines.emplace_back("ring of " + std::to_string(lines) + " lines", ring);
    }
    // Triangles with a round side, as between a hexagon and a hole.
    ExPolygon hexagon = circle(9., 6);
    hexagon.holes.emplace_back(circle(7.2, 120, true).contour);
    outlines.emplace_back("hexagon with a hole", hexagon);
    for (const auto &[name, shape] : outlines) {
        const Filled   spiral  = fill(ipFermatSpiral, shape, 0.);
        const Polygons covered = spiral.covered();
        double largest_gap = 0.;
        for (const ExPolygon &gap : opening_ex(diff_ex(to_polygons(shape), covered), float(scale_(0.25 * line_spacing))))
            largest_gap = std::max(largest_gap, mm2(gap.area()));
        INFO(name << ": printed " << spiral.printed() / mm2(shape.area()) << ", largest gap " << largest_gap << " mm2");
        CHECK(largest_gap < 0.3);
        CHECK(std::abs(spiral.printed() / mm2(shape.area()) - 1.) < 0.1);
        CHECK(mm2(area(diff(covered, offset(shape, float(scale_(0.3 * line_spacing)))))) < 0.5);
    }
}

TEST_CASE("Fermat spiral infill: lines narrower than the layer height", "[FermatSpiral]") {
    // These stopped the slicing: "Invalid spacing supplied to Flow::with_spacing()".
    auto config = DynamicPrintConfig::full_print_config_with({
        { "top_fill_pattern", "fermatspiral" }, { "bottom_fill_pattern", "fermatspiral" }, { "layer_height", 0.24 }, { "first_layer_height", 0.24 },
        { "nozzle_diameter", "0.4" }, { "extrusion_width", 0.4 }, { "first_layer_extrusion_width", 0.4 }, { "solid_infill_extrusion_width", 0.4 },
        { "top_infill_extrusion_width", 0.4 }, { "perimeters", 1 }, { "gcode_comments", 1 }
    });
    double narrowest = 1.;
    // At some widths a fraction of a line is left in the middle.
    for (double width = 1.4; width < 2.4; width += 0.1) {
        const std::string gcode = Test::slice({ TriangleMesh(make_cube(20., width, 0.48)) }, config);
        bool              solid = false;
        std::istringstream stream(gcode);
        for (std::string line; std::getline(stream, line);)
            if (line.rfind(";TYPE:", 0) == 0)
                solid = line.find("olid infill") != std::string::npos;
            else if (solid && line.rfind(";WIDTH:", 0) == 0)
                narrowest = std::min(narrowest, std::atof(line.c_str() + 7));
    }
    INFO("narrowest line " << narrowest);
    CHECK(narrowest < 0.24);
}

TEST_CASE("Tiled infill: same on every layer", "[TiledInfill]") {
    const ExPolygon shape = rectangle(-20., -20., 40., 40.);
    for (const auto &[name, pattern] : patterns) {
        INFO(name);
        CHECK(fill(pattern, shape, 12., 0).polylines == fill(pattern, shape, 12., 1).polylines);
    }
}

namespace {

// Length of the extrusions of a type per direction in degrees (0 to 179).
std::map<int, double> directions(const std::string &gcode, const std::string &type, double min_length = 1.)
{
    std::map<int, double> out;
    std::string           current_type;
    GCodeReader           parser;
    parser.parse_buffer(gcode, [&](GCodeReader &self, const GCodeReader::GCodeLine &line) {
        const std::string &raw = line.raw();
        if (raw.rfind(";TYPE:", 0) == 0)
            current_type = raw.substr(6);
        else if (current_type == type && line.cmd_is("G1") && line.dist_E(self) > 0 && line.dist_XY(self) > min_length) {
            const double a = std::atan2(line.dist_Y(self), line.dist_X(self)) * 180. / M_PI;
            out[int(std::lround(std::fmod(a + 360., 180.))) % 180] += line.dist_XY(self);
        }
    });
    return out;
}

} // namespace

TEST_CASE("Tiled infill: G-code", "[TiledInfill]") {
    auto config = [](const std::string &top, const std::string &bottom) {
        return DynamicPrintConfig::full_print_config_with({
            { "top_fill_pattern", top }, { "bottom_fill_pattern", bottom }, { "solid_infill_tile_size", 5 },
            { "solid_infill_direction", 0 }, { "fill_density", "20%" }
        });
    };
    const std::string stock = Test::slice({ TestMesh::cube_20x20x20 }, config("monotonic", "monotonic"));

    SECTION("Directions of the top tiles") {
        const std::string blocks = Test::slice({ TestMesh::cube_20x20x20 }, config("tumblingblocks", "monotonic"));
        const auto        dirs   = directions(blocks, "Top solid infill");
        double total = 0., expected = 0.;
        for (const auto &[degrees, length] : dirs) {
            total += length;
            if (degrees == 30 || degrees == 90 || degrees == 150)
                expected += length;
        }
        REQUIRE(total > 0.);
        CHECK(expected / total > 0.98);
        for (int degrees : { 30, 90, 150 })
            CHECK(dirs.at(degrees) / total > 0.15);
        // The internal solid infill doesn't change.
        CHECK(directions(blocks, "Solid infill") == directions(stock, "Solid infill"));
    }
    SECTION("Every pattern, top and bottom") {
        for (const auto &[name, pattern] : patterns) {
            INFO(name);
            CHECK(directions(Test::slice({ TestMesh::cube_20x20x20 }, config(name, name)), "Top solid infill", 0.1).size() > 1);
        }
        CHECK(! directions(Test::slice({ TestMesh::cube_20x20x20 }, config("fermatspiral", "fermatspiral")), "Top solid infill").empty());
    }
    SECTION("Outline") {
        // Along the borders of the squares, also where the lines of both squares end.
        DynamicPrintConfig outlined = config("basketweave", "monotonic");
        const auto         plain    = directions(Test::slice({ TestMesh::cube_20x20x20 }, outlined), "Top solid infill", 4.5);
        outlined.set_deserialize_strict({ { "solid_infill_tile_outline", "1" } });
        const std::string  gcode    = Test::slice({ TestMesh::cube_20x20x20 }, outlined);
        CHECK(directions(gcode, "Top solid infill", 4.5) != plain);
        // The internal solid infill doesn't change.
        CHECK(directions(gcode, "Solid infill") == directions(stock, "Solid infill"));
    }
    SECTION("The tile size and outline are ignored by other patterns") {
        DynamicPrintConfig other = config("monotonic", "monotonic");
        other.set_deserialize_strict({ { "solid_infill_tile_size", "30" }, { "solid_infill_tile_outline", "1" } });
        CHECK(directions(Test::slice({ TestMesh::cube_20x20x20 }, other), "Top solid infill") == directions(stock, "Top solid infill"));
    }
}
