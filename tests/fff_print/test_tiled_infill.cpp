#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <cstdlib>
#include <fstream>
#include <map>
#include <memory>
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
    { "sunburst", ipSunburst }, { "voronoi", ipVoronoi }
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

TEST_CASE("Tiled infill: same on every layer", "[TiledInfill]") {
    const ExPolygon shape = rectangle(-20., -20., 40., 40.);
    for (const auto &[name, pattern] : patterns) {
        INFO(name);
        CHECK(fill(pattern, shape, 12., 0).polylines == fill(pattern, shape, 12., 1).polylines);
    }
}

namespace {

// Length of the extrusions of a type per direction in degrees (0 to 179).
std::map<int, double> directions(const std::string &gcode, const std::string &type)
{
    std::map<int, double> out;
    std::string           current_type;
    GCodeReader           parser;
    parser.parse_buffer(gcode, [&](GCodeReader &self, const GCodeReader::GCodeLine &line) {
        const std::string &raw = line.raw();
        if (raw.rfind(";TYPE:", 0) == 0)
            current_type = raw.substr(6);
        else if (current_type == type && line.cmd_is("G1") && line.dist_E(self) > 0 && line.dist_XY(self) > 1.) {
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
            CHECK(directions(Test::slice({ TestMesh::cube_20x20x20 }, config(name, name)), "Top solid infill").size() > 1);
        }
    }
    SECTION("The tile size is ignored by other patterns") {
        DynamicPrintConfig other = config("monotonic", "monotonic");
        other.set_deserialize_strict({ { "solid_infill_tile_size", "30" } });
        CHECK(directions(Test::slice({ TestMesh::cube_20x20x20 }, other), "Top solid infill") == directions(stock, "Top solid infill"));
    }
}
