#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <cstdlib>
#include <fstream>
#include <map>
#include <memory>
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

// Solid infill in tiles: basketweave, herringbone, tumblingblocks, sunburst, voronoi.

namespace {

constexpr double line_spacing = 0.45;

const std::vector<std::pair<std::string, InfillPattern>> patterns {
    { "basketweave", ipBasketWeave }, { "herringbone", ipHerringbone }, { "tumblingblocks", ipTumblingBlocks },
    { "sunburst", ipSunburst }, { "voronoi", ipVoronoi }, { "fishscales", ipFishScales }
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

double mm2(double scaled_area) { return scaled_area * SCALING_FACTOR * SCALING_FACTOR; }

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
                CHECK(uncovered < mono_uncovered + 0.03);
                CHECK(outside < 0.5);
                // Lines at a few degrees to a border leave thin triangles up to 1.3 mm2, a missing line of 5 mm about 2 mm2.
                CHECK(largest_gap < 1.5);
                for (coordf_t s : tiled.spacings)
                    CHECK((s > 0.79 * line_spacing && s < 1.21 * line_spacing));
            }
    }
}

TEST_CASE("Fermat spiral infill", "[FermatSpiral]") {
    for (const auto &[shape_name, shape] : shapes()) {
        const double  shape_area = mm2(shape.area());
        const Filled  spiral     = fill(ipFermatSpiral, shape, 0.);
        const Polygons covered   = spiral.covered();
        const ExPolygons wide    = opening_ex(diff_ex(to_polygons(shape), covered), float(scale_(0.25 * line_spacing)));
        double largest_gap = 0., spiral_length = 0., total = 0.;
        for (const ExPolygon &gap : wide)
            largest_gap = std::max(largest_gap, mm2(gap.area()));
        for (const Polyline &polyline : spiral.polylines) {
            total += polyline.length();
            spiral_length = std::max(spiral_length, polyline.length());
        }
        INFO(shape_name << ": printed " << spiral.printed() / shape_area << ", largest gap " << largest_gap << " mm2, longest line " << spiral_length / total
             << " of the total, " << spiral.polylines.size() << " lines");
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
        REQUIRE(spiral.polylines.size() == spiral.spacings.size());
        CHECK(std::abs(spiral.printed() / shape_area - 1.) < 0.03);
        CHECK(largest_gap < 1.5);
        CHECK(mm2(area(diff(covered, offset(shape, float(scale_(0.25 * line_spacing)))))) < 0.5);
        // A ring may take one spiral from outside and one around the hole.
        CHECK(spiral_length / total > (shape.holes.empty() ? 0.9 : 0.45));
        if (shape.holes.empty()) {
            // The line winds in over half of the loops and out over the others, it doesn't turn back after every loop.
            const Vec2d middle = shape.contour.centroid().cast<double>();
            const Polyline &line = *std::max_element(spiral.polylines.begin(), spiral.polylines.end(), [](const Polyline &l, const Polyline &r) { return l.length() < r.length(); });
            double angle = 0., angle_max = 0.;
            for (size_t i = 1; i < line.points.size(); ++ i) {
                const Vec2d a = line.points[i - 1].cast<double>() - middle;
                const Vec2d b = line.points[i].cast<double>() - middle;
                angle += std::atan2(cross2(a, b), a.dot(b));
                angle_max = std::max(angle_max, std::abs(angle));
            }
            const Vec2d  size  = unscaled<double>(get_extents(shape).size());
            const double loops = 0.5 * std::min(size.x(), size.y()) / line_spacing;
            INFO("turns " << angle_max / (2. * M_PI) << ", loops " << loops);
            CHECK(angle_max / (2. * M_PI) > 0.4 * loops);
        }
        // The spiral doesn't cross itself.
        const Polyline &longest = *std::max_element(spiral.polylines.begin(), spiral.polylines.end(), [](const Polyline &l, const Polyline &r) { return l.length() < r.length(); });
        const double expected = longest.length() * scale_(spiral.spacings[&longest - spiral.polylines.data()]);
        CHECK(area(offset(longest, float(scale_(0.45 * line_spacing)))) > 0.87 * expected);
    }
}

TEST_CASE("Fermat spiral infill: the crossings between the loops follow a crease", "[FermatSpiral]") {
    for (const auto &[shape_name, shape] : shapes()) {
        if (shape.contour.size() != 4)
            continue;
        const Filled    spiral  = fill(ipFermatSpiral, shape, 0.);
        const Polyline &longest = *std::max_element(spiral.polylines.begin(), spiral.polylines.end(), [](const Polyline &l, const Polyline &r) { return l.length() < r.length(); });
        size_t crossings = 0, away = 0;
        double farthest = 0.;
        for (const Line &line : longest.lines()) {
            // The long sides of the loops are longer, the middle is made of short lines only.
            if (unscaled<double>(line.length()) > 1.5 * line_spacing)
                continue;
            std::vector<double> sides;
            for (const Line &side : shape.contour.lines())
                sides.emplace_back(unscaled<double>(side.distance_to(line.midpoint())));
            std::sort(sides.begin(), sides.end());
            ++ crossings;
            farthest = std::max(farthest, sides[1] - sides[0]);
            if (sides[1] - sides[0] > 3. * line_spacing)
                ++ away;
        }
        const Vec2d  size  = unscaled<double>(get_extents(shape).size());
        const double loops = 0.5 * std::min(size.x(), size.y()) / line_spacing;
        INFO(shape_name << ": " << crossings << " crossings, " << away << " away from the creases, farthest " << farthest << " mm, loops " << loops);
        CHECK(crossings > loops);
        CHECK(away <= 4);
    }
}

TEST_CASE("Fermat spiral infill: outlines with inner corners, splitting in two or without corners", "[FermatSpiral]") {
    const std::vector<std::pair<std::string, ExPolygon>> outlines {
        { "L", ExPolygon(Polygon::new_scale({ { -20., -20. }, { 20., -20. }, { 20., -5. }, { 0., -5. }, { 0., 25. }, { -20., 25. } })) },
        { "dumbbell", ExPolygon(Polygon::new_scale({ { -30., -12. }, { -8., -12. }, { -8., -4. }, { 8., -4. }, { 8., -12. }, { 30., -12. },
                                                     { 30., 12. }, { 8., 12. }, { 8., 4. }, { -8., 4. }, { -8., 12. }, { -30., 12. } })) },
        { "circle", circle(20., 180) }
    };
    for (const auto &[name, shape] : outlines) {
        const Filled spiral  = fill(ipFermatSpiral, shape, 0.);
        double       longest = 0., total = 0., largest_gap = 0.;
        for (const Polyline &polyline : spiral.polylines) {
            longest = std::max(longest, polyline.length());
            total += polyline.length();
        }
        for (const ExPolygon &gap : opening_ex(diff_ex(to_polygons(shape), spiral.covered()), float(scale_(0.25 * line_spacing))))
            largest_gap = std::max(largest_gap, mm2(gap.area()));
        INFO(name << ": printed " << spiral.printed() / mm2(shape.area()) << ", largest gap " << largest_gap << " mm2, longest line " << longest / total);
        CHECK(std::abs(spiral.printed() / mm2(shape.area()) - 1.) < 0.03);
        CHECK(largest_gap < 1.5);
        CHECK(longest / total > 0.9);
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
    SECTION("The tile size is ignored by other patterns") {
        DynamicPrintConfig other = config("monotonic", "monotonic");
        other.set_deserialize_strict({ { "solid_infill_tile_size", "30" } });
        CHECK(directions(Test::slice({ TestMesh::cube_20x20x20 }, other), "Top solid infill") == directions(stock, "Top solid infill"));
    }
}
