#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>

#include <boost/algorithm/string/predicate.hpp>
#include <algorithm>
#include <cmath>
#include <limits>
#include <random>
#include <string>
#include <vector>

#include "libslic3r/libslic3r.h"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/Fill/GradualInfill.hpp"
#include "libslic3r/GCodeReader.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "test_data.hpp"

using namespace Slic3r;
using namespace Slic3r::Test;

namespace {

PrintRegionConfig region_config(double density, InfillPattern pattern, double top, int steps)
{
    PrintRegionConfig config = PrintRegionConfig::defaults();
    config.gradual_infill.value         = true;
    config.fill_density.value           = density;
    config.fill_pattern.value           = pattern;
    config.gradual_infill_density.value = top;
    config.gradual_infill_steps.value   = steps;
    return config;
}

ExPolygon square(double x0, double y0, double x1, double y1)
{
    return ExPolygon(Polygon{ Point::new_scale(x0, y0), Point::new_scale(x1, y0), Point::new_scale(x1, y1), Point::new_scale(x0, y1) });
}

// 60 x 40 mm, 12 mm high, the left half 20 mm high.
TriangleMesh stepped_block()
{
    TriangleMesh low = make_cube(60., 40., 12.);
    TriangleMesh high = make_cube(30., 40., 20.);
    low.merge(high);
    return low;
}

struct GLine
{
    int         layer;
    double      z;
    std::string type;
    Vec2d       a, b;
    double      E;
    double length() const { return (b - a).norm(); }
    // Direction in degrees, 0 to 180.
    int    angle() const { return (int(std::lround(std::atan2(b.y() - a.y(), b.x() - a.x()) * 180. / M_PI)) + 360) % 180; }
};

// 40 x 40 mm, the top rises from 8 to 15 mm (10 degrees, 1.1 mm per layer).
TriangleMesh sloped_block()
{
    indexed_triangle_set its = its_make_cube(40., 40., 8.);
    for (stl_vertex &v : its.vertices)
        if (v.z() > 1.f && v.x() > 1.f)
            v.z() = 15.f;
    return TriangleMesh(its);
}

std::vector<GLine> slice_lines(std::initializer_list<ConfigBase::SetDeserializeItem> items, std::string *out = nullptr, const TriangleMesh &mesh = stepped_block())
{
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({ { "layer_height", "0.2" }, { "first_layer_height", "0.2" }, { "fill_density", "5%" }, { "fill_pattern", "grid" },
        { "infill_extrusion_width", "0.4" }, { "skirts", "0" }, { "top_solid_layers", "4" }, { "bottom_solid_layers", "4" }, { "seam_position", "rear" } });
    config.set_deserialize_strict(items);
    Print print;
    Model model;
    init_print({ mesh }, print, model, config);
    const std::string gcode = Test::gcode(print);
    if (out)
        *out = gcode;
    std::vector<GLine> lines;
    int               layer = -1;
    std::string       type;
    GCodeReader       parser;
    parser.parse_buffer(gcode, [&](GCodeReader &self, const GCodeReader::GCodeLine &line) {
        const std::string &raw = line.raw();
        if (boost::starts_with(raw, ";LAYER_CHANGE"))
            ++ layer;
        else if (boost::starts_with(raw, ";TYPE:"))
            type = raw.substr(6);
        else if (line.cmd_is("G1") && line.dist_E(self) > 0 && line.dist_XY(self) > 0)
            // The object is centered at 100, 100.
            lines.push_back({ layer, double(self.z()), type, Vec2d(self.x() - 100., self.y() - 100.), Vec2d(line.new_X(self) - 100., line.new_Y(self) - 100.), line.dist_E(self) });
    });
    return lines;
}

bool sparse(const GLine &l) { return l.type == "Internal infill" || l.type == "Internal bridge infill"; }

// Length of the sparse infill in a direction, of the lines on one half of the block.
double length(const std::vector<GLine> &lines, double z, bool left, int angle, const char *type = nullptr)
{
    double out = 0.;
    for (const GLine &l : lines)
        if (std::abs(l.z - z) < 0.01 && sparse(l) && (type == nullptr || l.type == type) && (0.5 * (l.a.x() + l.b.x()) < 0.) == left &&
            (angle < 0 || std::abs(l.angle() - angle) < 3))
            out += l.length();
    return out;
}

const std::initializer_list<ConfigBase::SetDeserializeItem> gradual { { "gradual_infill", "1" } };

} // namespace

TEST_CASE("Gradual infill: densities of the steps", "[GradualInfill]") {
    // 5 % grid has lines as far apart as 2.5 % parallel lines.
    const std::vector<double> densities = gradual_infill_densities(region_config(5, ipGrid, 13, 3));
    REQUIRE(densities.size() == 3);
    CHECK(densities[0] == Catch::Approx(13.));
    CHECK(densities[1] == Catch::Approx(13. / std::pow(5.2, 1. / 3.)));
    CHECK(densities[2] == Catch::Approx(13. / std::pow(5.2, 2. / 3.)));
    // As dense as the top already, solid, hollow, lightning, off.
    CHECK(gradual_infill_densities(region_config(40, ipGrid, 13, 3)).empty());
    CHECK(gradual_infill_densities(region_config(100, ipRectilinear, 13, 3)).empty());
    CHECK(gradual_infill_densities(region_config(0, ipGrid, 13, 3)).empty());
    CHECK(gradual_infill_densities(region_config(5, ipLightning, 13, 3)).empty());
    PrintRegionConfig off = region_config(5, ipGrid, 13, 3);
    off.gradual_infill.value = false;
    CHECK(gradual_infill_densities(off).empty());
    // Not more steps than useful.
    CHECK(gradual_infill_densities(region_config(20, ipGrid, 13, 6)).size() == 1);
    CHECK(gradual_infill_densities(region_config(5, ipGrid, 13, 6)).size() == 5);
}

TEST_CASE("Gradual infill: areas of the steps", "[GradualInfill]") {
    const PrintRegionConfig config = region_config(5, ipGrid, 13, 3);
    // Two islands, a top above a corner of the first.
    const ExPolygons        internal { square(0, 0, 200, 200), square(201, 0, 300, 100) };
    const Polygons          top      { square(0, 0, 60, 60).contour };
    double last = 0;
    for (int step = 0; step < 3; ++ step) {
        // The distance decides which step is the first.
        const std::vector<GradualInfillArea> areas = gradual_infill_areas(config, internal, { { step + 0.5, top } }, 0.4);
        // The lower steps are only a ring around the first one, all of them together reach as far as below.
        REQUIRE(areas.size() == size_t(3 - step));
        CHECK(areas.front().step == step);
        // Contains the area below the top, each lower step reaches further, not through the wall to the other island.
        CHECK(diff_ex(top, areas.front().expolygons).empty());
        CHECK(area(areas.front().expolygons) > last);
        last = area(areas.front().expolygons);
        for (const GradualInfillArea &a : areas)
            CHECK(diff_ex(a.expolygons, ExPolygons{ internal.front() }).empty());
    }
    CHECK(gradual_infill_areas(config, internal, { { 3.1, top } }, 0.4).empty());
    CHECK(gradual_infill_areas(config, internal, {}, 0.4).empty());
    // Two tops at different heights: the denser step wins, the areas don't overlap.
    const Polygons far_top { square(0, 100, 60, 200).contour };
    const std::vector<GradualInfillArea> areas = gradual_infill_areas(config, internal, { { 0.1, top }, { 2.1, far_top } }, 0.4);
    REQUIRE(areas.size() == 3);
    CHECK(area(intersection_ex(areas[0].expolygons, areas[2].expolygons)) < scaled<double>(0.1) * scaled<double>(0.1));
    CHECK(area(intersection_ex(areas[0].expolygons, areas[1].expolygons)) < scaled<double>(0.1) * scaled<double>(0.1));
}

TEST_CASE("Gradual infill: a top a little below its neighbor uses the same steps", "[GradualInfill]") {
    const Polygons text = { square(20, 20, 30, 30).contour }, next = { square(31, 0, 60, 60).contour }, far_top = { square(100, 0, 120, 20).contour };
    std::vector<GradualInfillTop> tops { { 9.6, text }, { 9.6, far_top }, { 10., next }, { 9.2, { square(0, 0, 19, 60).contour } } };
    align_gradual_infill_tops(tops, 0.5, 6.);
    REQUIRE(tops.size() == 4);
    // Highest first. The slope is not shifted more than allowed, a top further away not at all.
    CHECK(tops[0].bottom_z == 10.);
    CHECK(tops[1].bottom_z == 10.);
    CHECK(tops[1].polygons == text);
    CHECK(tops[2].bottom_z == 9.6);
    CHECK(tops[3].bottom_z == 9.2);
}

TEST_CASE("Gradual infill: lines are cut without mixing up their points", "[GradualInfill]") {
    // Clipper returns (5, 4) (2, 0) (7, 2) (4, 2) for this line, although it does not touch the area: a line from (2, 0) to (7, 2) which was not there.
    const Polyline  line { Point::new_scale(7., 2.), Point::new_scale(4., 2.), Point::new_scale(2., 0.), Point::new_scale(5., 4.) };
    const Polylines outside = gradual_infill_cut({ line }, { square(3.5, 3.5, 4.5, 4.5) }, false);
    REQUIRE(outside.size() == 1);
    Points points = outside.front().points;
    if (points.front() != line.points.front())
        std::reverse(points.begin(), points.end());
    CHECK(points == line.points);
    CHECK(gradual_infill_cut({ line }, { square(3.5, 3.5, 4.5, 4.5) }, true).empty());

    // Random zigzag lines with many horizontal segments: every part lies on the line, on the right side of the border, and nothing is missing.
    std::mt19937 rng(1);
    const auto random = [&rng](int n) { return int(rng() % n); };
    size_t not_on_line = 0, wrong_side = 0, wrong_length = 0;
    for (int i = 0; i < 2000; ++ i) {
        Points zigzag { Point::new_scale(random(12), random(12)) };
        for (int n = 2 + random(9); n > 0; -- n)
            zigzag.emplace_back(Point::new_scale(random(12), 0.) + Point(0, random(2) ? zigzag.back().y() : Point::new_scale(0., random(12)).y()));
        zigzag.erase(std::unique(zigzag.begin(), zigzag.end()), zigzag.end());
        if (zigzag.size() < 2)
            continue;
        const Lines      segments = Polyline(zigzag).lines();
        const double     x0 = 0.5 + random(9), y0 = 0.5 + random(9), x1 = x0 + 1. + random(5), y1 = y0 + 1. + random(5);
        const ExPolygons area { square(x0, y0, x1, y1) };
        // A line may touch a corner.
        const ExPolygon  grown = square(x0 - 0.001, y0 - 0.001, x1 + 0.001, y1 + 0.001), shrunk = square(x0 + 0.001, y0 + 0.001, x1 - 0.001, y1 - 0.001);
        double           length = 0.;
        for (const bool inside : { false, true })
            for (const Polyline &part : gradual_infill_cut({ Polyline(zigzag) }, area, inside))
                for (const Line &l : part.lines()) {
                    length += l.length();
                    double distance = std::numeric_limits<double>::max();
                    for (const Line &s : segments)
                        distance = std::min(distance, std::max(s.distance_to(l.a), s.distance_to(l.b)));
                    not_on_line += distance > 10.;
                    wrong_side  += l.length() > scaled<double>(0.001) && (inside ? ! grown.contains(l.midpoint()) : shrunk.contains(l.midpoint()));
                }
        wrong_length += std::abs(length - Polyline(zigzag).length()) > scaled<double>(0.001);
    }
    CHECK(not_on_line == 0);
    CHECK(wrong_side == 0);
    CHECK(wrong_length == 0);
}

TEST_CASE("Gradual infill: steps below both tops of a stepped block", "[GradualInfill]") {
    const std::vector<GLine> stock = slice_lines({});
    const std::vector<GLine> lines = slice_lines(gradual);
    // The tops' internal bridges are at 11.4 and 19.4: sparse infill up to 11.2 / 19.2, the steps are 1 mm (5 layers) high.
    // Right below the tops: 13 % lines across fill_angle, only few links in other directions.
    for (const auto &[z, left] : { std::pair{ 11.2, false }, std::pair{ 19.2, true } }) {
        INFO("z " << z);
        CHECK(length(lines, z, left, 135) > 2. * length(stock, z, left, 135));
        CHECK(length(lines, z, left, 45) < 0.1 * length(lines, z, left, 135));
        // The second step is turned by 90 degrees and has fewer lines, the third as the first.
        CHECK(length(lines, z - 1., left, 45) > 4. * length(lines, z - 1., left, 135));
        CHECK(length(lines, z - 1., left, 45) < length(lines, z, left, 135));
        CHECK(length(lines, z - 2., left, 135) > 4. * length(lines, z - 2., left, 45));
        CHECK(length(lines, z - 2., left, 135) < length(lines, z - 1., left, 45));
        // The first layer of every step is a bridge, the next ones are not.
        for (int step = 0; step < 3; ++ step) {
            const double start = z - 0.8 - step;
            CHECK(length(lines, start, left, -1, "Internal bridge infill") > 0.9 * length(lines, start, left, -1));
            CHECK(length(lines, start + 0.2, left, -1, "Internal bridge infill") < 0.1 * length(lines, start + 0.2, left, -1));
        }
        // Below the steps: the normal infill.
        CHECK(length(lines, z - 4., left, -1) == Catch::Approx(length(stock, z - 4., left, -1)).epsilon(0.01));
    }
    // No denser infill far from the lower top: the outer part of the high half keeps the grid.
    double grid[2] { 0., 0. };
    for (const GLine &l : lines)
        if (std::abs(l.z - 11.2) < 0.01 && sparse(l) && std::max(l.a.x(), l.b.x()) < -12.)
            grid[l.angle() > 90 ? 1 : 0] += l.length();
    CHECK(grid[0] > 5.);
    CHECK(grid[1] > 5.);
}

TEST_CASE("Gradual infill: the lowest step crosses the lines of the aligned rectilinear infill", "[GradualInfill]") {
    for (const char *steps : { "1", "2", "3" }) {
        INFO("steps " << steps);
        const std::vector<GLine> lines = slice_lines({ { "fill_pattern", "alignedrectilinear" }, { "fill_density", "3%" }, { "gradual_infill", "1" }, { "gradual_infill_steps", steps } });
        const double             start = 19.2 - 0.8 - (std::atoi(steps) - 1);
        CHECK(length(lines, start - 0.2, true, 45) > 4. * length(lines, start - 0.2, true, 135));
        CHECK(length(lines, start, true, 135) > 4. * length(lines, start, true, 45));
        CHECK(length(lines, start, true, -1, "Internal bridge infill") > 0.9 * length(lines, start, true, -1));
    }
}

TEST_CASE("Gradual infill: the lowest step crosses the layer below with patterns that turn every layer", "[GradualInfill]") {
    for (const char *pattern : { "rectilinear", "line", "zigzag" })
        // The step starts on an odd or an even layer.
        for (const char *height : { "1", "1.2" }) {
            INFO(pattern << " step height " << height);
            const std::vector<GLine> lines = slice_lines({ { "fill_pattern", pattern }, { "gradual_infill", "1" }, { "gradual_infill_steps", "1" }, { "gradual_infill_step_height", height } });
            double start = 0.;
            for (const GLine &l : lines)
                if (l.type == "Internal bridge infill" && l.z > 17.5 && l.z < 19.3 && start == 0.)
                    start = l.z;
            REQUIRE(start > 0.);
            CHECK(length(lines, start, true, 135) > 4. * length(lines, start, true, 45));
            CHECK(length(lines, start - 0.2, true, 45) > length(lines, start - 0.2, true, 135));
        }
}

TEST_CASE("Gradual infill: steps below a gentle slope", "[GradualInfill]") {
    // The solid infill grows by a few lines per layer over the sparse infill, there are no internal bridges.
    const std::vector<GLine> stock = slice_lines({ { "fill_pattern", "alignedrectilinear" } }, nullptr, sloped_block());
    const std::vector<GLine> lines = slice_lines({ { "fill_pattern", "alignedrectilinear" }, { "gradual_infill", "1" } }, nullptr, sloped_block());
    CHECK(std::none_of(stock.begin(), stock.end(), [](const GLine &l) { return l.z > 9. && l.z < 11. && l.type == "Internal bridge infill"; }));
    CHECK(length(lines, 10., true, -1) + length(lines, 10., false, -1) > 1.4 * (length(stock, 10., true, -1) + length(stock, 10., false, -1)));
    // Nothing changes far below.
    CHECK(length(lines, 3., true, -1) == Catch::Approx(length(stock, 3., true, -1)).epsilon(0.01));
}

TEST_CASE("Gradual infill: the steps start with a bridge in a thin wall too", "[GradualInfill]") {
    // Narrower than the gaps of the lower steps.
    const std::vector<GLine> lines = slice_lines({ { "fill_pattern", "alignedrectilinear" }, { "fill_density", "3%" }, { "gradual_infill", "1" } }, nullptr, make_cube(40., 9., 20.));
    for (int step = 0; step < 3; ++ step) {
        const double start = 19.2 - 0.8 - step;
        INFO("step " << step);
        CHECK(length(lines, start, true, -1, "Internal bridge infill") > 0.9 * length(lines, start, true, -1));
        for (int i = 1; i < 5; ++ i)
            CHECK(length(lines, start + 0.2 * i, true, -1, "Internal bridge infill") < 0.1 * length(lines, start + 0.2 * i, true, -1));
    }
}

TEST_CASE("Gradual infill: with combined infill layers and other patterns", "[GradualInfill]") {
    for (const char *pattern : { "grid", "cubic", "gyroid", "supportcubic", "rectilinear", "honeycomb" })
        for (const char *combine : { "0", "1" }) {
            INFO(pattern << " combined " << combine);
            const std::vector<GLine> stock = slice_lines({ { "fill_pattern", pattern }, { "automatic_infill_combination", combine } });
            const std::vector<GLine> lines = slice_lines({ { "fill_pattern", pattern }, { "automatic_infill_combination", combine }, { "gradual_infill", "1" } });
            double under[2] { 0., 0. }, below[2] { 0., 0. };
            for (int i = 0; i < 2; ++ i)
                for (const GLine &l : i == 0 ? stock : lines)
                    if (sparse(l)) {
                        // The top step (1 mm below the top) and everything below the steps.
                        if (l.z > 18.3 && l.z < 19.3)
                            under[i] += l.E;
                        else if (l.z < 8.)
                            below[i] += l.E;
                    }
            CHECK(under[1] > 1.4 * under[0]);
            CHECK(below[1] == Catch::Approx(below[0]).epsilon(0.02));
        }
}

TEST_CASE("Gradual infill: off or not possible gives the normal infill", "[GradualInfill]") {
    const auto body = [](std::string gcode) {
        // Without the settings at the end and the line with the time of the export.
        gcode.erase(gcode.find("; prusaslicer_config = begin"));
        return gcode.substr(gcode.find('\n'));
    };
    std::string stock, off, dense;
    slice_lines({}, &stock);
    slice_lines({ { "gradual_infill_steps", "5" }, { "gradual_infill_density", "30%" }, { "gradual_infill_step_height", "3" } }, &off);
    CHECK(body(stock) == body(off));
    slice_lines({ { "fill_density", "40%" } }, &stock);
    slice_lines({ { "fill_density", "40%" }, { "gradual_infill", "1" } }, &dense);
    CHECK(body(stock) == body(dense));
}
