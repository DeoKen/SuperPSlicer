#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>

#include <algorithm>
#include <cmath>
#include <functional>
#include <string>
#include <vector>
#include <boost/algorithm/string/predicate.hpp>

#include "libslic3r/libslic3r.h"
#include "libslic3r/Config.hpp"
#include "libslic3r/GCodeReader.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "libslic3r/TriangleSelector.hpp"
#include "test_data.hpp"

using namespace Slic3r;
using namespace Slic3r::Test;

// Fork: seam_avoid_overhangs (doc section 54).

namespace {

// Straight walls between two polygons with the same number of points (counter-clockwise), at z = 0 and z = height.
TriangleMesh loft(const std::vector<Vec2d> &bottom, const std::vector<Vec2d> &top, double height)
{
    REQUIRE(bottom.size() == top.size());
    const int            n = int(bottom.size());
    indexed_triangle_set its;
    for (const Vec2d &p : bottom)
        its.vertices.emplace_back(float(p.x()), float(p.y()), 0.f);
    for (const Vec2d &p : top)
        its.vertices.emplace_back(float(p.x()), float(p.y()), float(height));
    for (int i = 0; i < n; ++ i) {
        const int j = (i + 1) % n;
        its.indices.emplace_back(i, j, n + j);
        its.indices.emplace_back(i, n + j, n + i);
    }
    for (int i = 1; i + 1 < n; ++ i) {
        its.indices.emplace_back(0, i + 1, i);
        its.indices.emplace_back(n, n + i, n + i + 1);
    }
    return TriangleMesh(its);
}

double lean(double degrees, double height) { return height * std::tan(degrees * PI / 180.); }

// A block of 20 x 20 mm at the bottom, its rear side leans out by rear degrees, the other sides by sides degrees.
TriangleMesh block(double rear, double sides, double height)
{
    const double r = lean(rear, height), s = lean(sides, height);
    return loft({ { 0, 0 }, { 20, 0 }, { 20, 20 }, { 0, 20 } }, { { -s, -s }, { 20 + s, -s }, { 20 + s, 20 + r }, { -s, 20 + r } }, height);
}

// A square whose sides curve in, the middle of every side is 30 mm from the center, the corners 30 + out in x and y.
std::vector<Vec2d> pillow(double out)
{
    std::vector<Vec2d> points;
    for (int side = 0; side < 4; ++ side)
        for (int i = 0; i < 120; ++ i) {
            const double u = -1. + i / 60.; // Fine steps: no creases that count as corners.
            const Vec2d  p(30. + out * u * u, u * (30. + out));
            points.push_back(side == 0 ? p : side == 1 ? Vec2d(- p.y(), p.x()) : side == 2 ? Vec2d(- p) : Vec2d(p.y(), - p.x()));
        }
    return points;
}

struct LayerSeam { double z; Vec2d seam; double max_y; double max_x; };

// The first point of the external perimeter of every layer and its rearmost point.
std::vector<LayerSeam> seams(const std::string &gcode)
{
    std::vector<LayerSeam> out;
    std::string type;
    double      z = 0.;
    bool        first = false;
    GCodeReader parser;
    parser.parse_buffer(gcode, [&](GCodeReader &self, const GCodeReader::GCodeLine &line) {
        const std::string &raw = line.raw();
        if (boost::starts_with(raw, ";Z:")) {
            z     = std::stod(raw.substr(3));
            first = true;
        } else if (boost::starts_with(raw, ";TYPE:"))
            type = raw.substr(6);
        else if (line.cmd_is("G1") && line.dist_E(self) > 0 && line.dist_XY(self) > 0 && (type == "External perimeter" || type == "Overhang perimeter")) {
            if (first)
                out.push_back({ z, Vec2d(self.x(), self.y()), -1e9, -1e9 });
            first = false;
            out.back().max_y = std::max({ out.back().max_y, double(self.y()), double(line.new_Y(self)) });
            out.back().max_x = std::max({ out.back().max_x, double(self.x()), double(line.new_X(self)) });
        }
    });
    return out;
}

// The number of layers (above the first ones) whose seam is behind the layer below by more than a wall of 30 degrees.
size_t overhanging(const std::vector<LayerSeam> &layers)
{
    size_t count = 0;
    for (size_t i = 3; i < layers.size(); ++ i)
        count += layers[i].seam.y() > layers[i - 1].max_y + 0.13;
    return count;
}

std::vector<LayerSeam> slice(const TriangleMesh &mesh, const std::string &position, bool avoid, std::function<void(ModelVolume&)> change = {})
{
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config_with({ { "skirts", 0 }, { "perimeters", 1 }, { "layer_height", 0.2 }, { "fill_density", "10%" } });
    config.set_deserialize_strict({ { "seam_position", position }, { "seam_avoid_overhangs", avoid ? "1" : "0" } });
    Print print;
    Model model;
    init_print({ mesh }, print, model, config);
    if (change) {
        change(*model.objects.front()->volumes.front());
        print.apply(model, config);
    }
    std::vector<LayerSeam> out = seams(gcode(print));
    REQUIRE(out.size() > 15);
    return out;
}

} // namespace

TEST_CASE("Avoid seams on overhangs: one side leans out", "[SeamAvoidOverhangs]")
{
    const std::string position = GENERATE("rear", "aligned", "nearest", "random");
    INFO("seam_position = " << position);
    const TriangleMesh mesh = block(45., 0., 10.);
    CHECK(overhanging(slice(mesh, position, true)) == 0);
    if (position == "rear")
        CHECK(overhanging(slice(mesh, position, false)) > 40);
}

TEST_CASE("Avoid seams on overhangs: every side leans out", "[SeamAvoidOverhangs]")
{
    const std::string position = GENERATE("rear", "aligned", "nearest", "random");
    INFO("seam_position = " << position);
    // On a side of 38 degrees, not on the rear side of 50 degrees.
    const std::vector<LayerSeam> layers = slice(block(50., 38., 6.), position, true);
    size_t on_rear = 0;
    for (size_t i = 3; i < layers.size(); ++ i)
        on_rear += layers[i].seam.y() > layers[i - 1].max_y + 0.2;
    CHECK(on_rear == 0);
}

TEST_CASE("Avoid seams on overhangs: nearest doesn't take a corner on an overhang", "[SeamAvoidOverhangs]")
{
    // The corners lean out by 62 degrees, the middles of the sides are vertical.
    const double       height = 4.;
    const TriangleMesh mesh   = loft(pillow(0.), pillow(lean(62., height) / std::sqrt(2.)), height);
    auto corners = [](const std::vector<LayerSeam> &layers) {
        // Symmetric around the center of the bed.
        const Vec2d center(100., 100.);
        size_t      count = 0;
        for (size_t i = 3; i < layers.size(); ++ i) {
            const Vec2d d = (layers[i].seam - center).cwiseAbs();
            count += std::max(d.x(), d.y()) > layers[i - 1].max_x - center.x() + 0.2;
        }
        return count;
    };
    CHECK(corners(slice(mesh, "nearest", false)) > 10);
    CHECK(corners(slice(mesh, "nearest", true)) == 0);
}

TEST_CASE("Avoid seams on overhangs: an evenly leaning wall keeps an aligned seam", "[SeamAvoidOverhangs]")
{
    // 31 degrees, just above the limit: the seam stays on one line.
    const std::vector<LayerSeam> layers = slice(block(31., 31., 8.), "rear", true);
    for (size_t i = 3; i < layers.size(); ++ i) {
        INFO("z = " << layers[i].z);
        CHECK((layers[i].seam - layers[i - 1].seam).norm() < 0.5);
    }
}

TEST_CASE("Avoid seams on overhangs: painting decides first", "[SeamAvoidOverhangs]")
{
    const std::vector<LayerSeam> layers = slice(block(45., 0., 10.), "aligned", true, [](ModelVolume &volume) {
        TriangleSelector selector(volume.mesh());
        const indexed_triangle_set &its = volume.mesh().its;
        for (size_t i = 0; i < its.indices.size(); ++ i)
            if (its_face_normal(its, int(i)).y() > 0.5f)
                selector.set_facet(int(i), TriangleStateType::ENFORCER);
        volume.seam_facets.set(selector);
    });
    CHECK(overhanging(layers) > 40);
}
