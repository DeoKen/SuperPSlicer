#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>

#include <cmath>

#include "libslic3r/libslic3r.h"
#include "libslic3r/Config.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Print.hpp"
#include "test_data.hpp"

using namespace Slic3r;
using namespace Slic3r::Test;
using Catch::Approx;

// Hole size compensation (hole_size_compensation, hole_size_threshold), ported from SuperSlicer.

namespace {

struct Areas { double holes = 0; double contours = 0; };

// Hole and contour areas (mm²) of a middle layer of the first object.
Areas layer_areas(TestMesh mesh, std::initializer_list<Slic3r::ConfigBase::SetDeserializeItem> items)
{
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict(items);
    Print print;
    Test::init_and_process_print({ mesh }, print, config);
    const PrintObject &object = *print.objects().front();
    const Layer &layer = *object.layers()[object.layers().size() / 2];
    Areas out;
    for (const ExPolygon &expoly : layer.lslices) {
        out.contours += unscaled(unscaled(expoly.contour.area()));
        for (const Polygon &hole : expoly.holes)
            out.holes += unscaled(unscaled(std::abs(hole.area())));
    }
    return out;
}

} // namespace

TEST_CASE("Hole size compensation", "[HoleCompensation]") {
    const Areas stock = layer_areas(TestMesh::cube_with_hole, {});
    // 20 mm cube with a 10 x 10 mm hole.
    REQUIRE(stock.holes == Approx(100.).margin(1.));

    SECTION("negative: the convex hole gets bigger") {
        const Areas a = layer_areas(TestMesh::cube_with_hole, { { "hole_size_compensation", -0.5 } });
        CHECK(a.holes == Approx(11. * 11.).margin(1.5));
        CHECK(a.contours == Approx(stock.contours).margin(0.01));
    }
    SECTION("positive: the convex hole gets smaller") {
        const Areas a = layer_areas(TestMesh::cube_with_hole, { { "hole_size_compensation", 0.5 } });
        CHECK(a.holes == Approx(9. * 9.).margin(1.));
        CHECK(a.contours == Approx(stock.contours).margin(0.01));
    }
    SECTION("above four times the threshold the hole is not changed") {
        const Areas a = layer_areas(TestMesh::cube_with_hole, { { "hole_size_compensation", -0.5 }, { "hole_size_threshold", 20 } });
        CHECK(a.holes == Approx(stock.holes).margin(0.01));
    }
    SECTION("between the threshold and four times it the compensation fades out") {
        // Hole area 100 = 2 x threshold: a third of the compensation is lost.
        const Areas a = layer_areas(TestMesh::cube_with_hole, { { "hole_size_compensation", -0.5 }, { "hole_size_threshold", 50 } });
        CHECK(a.holes > stock.holes + 1.);
        CHECK(a.holes < 11. * 11. - 1.);
    }
}

TEST_CASE("Hole size compensation: concave holes are not changed", "[HoleCompensation]") {
    const Areas stock = layer_areas(TestMesh::cube_with_concave_hole, {});
    REQUIRE(stock.holes > 10.);
    const Areas a = layer_areas(TestMesh::cube_with_concave_hole, { { "hole_size_compensation", -0.5 } });
    CHECK(a.holes == Approx(stock.holes).margin(0.01));
}

TEST_CASE("Hole size compensation: a part standing in a hole stays", "[HoleCompensation]") {
    // Torture tests, 2026-12-24: a negative compensation cut the whole grown hole out, with everything standing in it.
    // A tube (20 / 16 mm) with a smaller tube (10 / 6 mm) in it, one object.
    const auto tube = [](double outer, double inner) {
        const int n = 64;
        indexed_triangle_set its;
        for (int i = 0; i < n; ++ i) {
            const double a = 2. * PI * i / n;
            for (const double r : { 0.5 * outer, 0.5 * inner })
                for (const float z : { 0.f, 2.f })
                    its.vertices.emplace_back(float(r * cos(a)), float(r * sin(a)), z);
        }
        for (int i = 0; i < n; ++ i) {
            // Outer bottom, outer top, inner bottom, inner top; of this corner and the next one.
            const int a = 4 * i, b = 4 * ((i + 1) % n);
            for (const auto &t : { Vec3i32(a, b, b + 1), Vec3i32(a, b + 1, a + 1), Vec3i32(a + 2, b + 3, b + 2), Vec3i32(a + 2, a + 3, b + 3),
                                   Vec3i32(a + 1, b + 1, b + 3), Vec3i32(a + 1, b + 3, a + 3), Vec3i32(a, b + 2, b), Vec3i32(a, a + 2, b + 2) })
                its.indices.emplace_back(t);
        }
        return its;
    };
    const auto layer_of = [&tube](const char *compensation) {
        indexed_triangle_set its = tube(20., 16.);
        its_merge(its, tube(10., 6.));
        DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
        config.set_deserialize_strict({ { "hole_size_compensation", compensation }, { "hole_size_threshold", "0" } });
        Print print;
        Model model;
        Test::init_print({ TriangleMesh(std::move(its)) }, print, model, config);
        print.process();
        const PrintObject &object = *print.objects().front();
        ExPolygons out = object.layers()[object.layers().size() / 2]->lslices;
        // The big tube first.
        std::sort(out.begin(), out.end(), [](const ExPolygon &a, const ExPolygon &b) { return a.contour.area() > b.contour.area(); });
        return out;
    };
    const auto mm2 = [](double area) { return std::abs(area) * SCALING_FACTOR * SCALING_FACTOR; };
    const ExPolygons stock = layer_of("0");
    REQUIRE(stock.size() == 2);
    for (const char *compensation : { "-0.2", "0.2" }) {
        INFO(compensation);
        const ExPolygons slices = layer_of(compensation);
        REQUIRE(slices.size() == 2);
        for (size_t i = 0; i < 2; ++ i) {
            REQUIRE(slices[i].holes.size() == 1);
            // The outlines stay, both holes change by 0.2 mm all around.
            CHECK(mm2(slices[i].contour.area()) == Approx(mm2(stock[i].contour.area())).epsilon(1e-3));
            const double d = 2. * std::sqrt(mm2(slices[i].holes.front().area()) / PI);
            CHECK(d == Approx((i == 0 ? 16. : 6.) - 2. * std::atof(compensation)).margin(0.03));
        }
    }
}

TEST_CASE("Hole size compensation: hole between two regions", "[HoleCompensation]") {
    // A modifier over half of the cube (other perimeter count) makes two regions around the hole: the ring filled by a
    // positive compensation is given to one of them, contour and hole together, so the hole stays open and shrinks.
    auto hole_area = [](const double compensation) {
        DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
        config.set_deserialize_strict({ { "hole_size_compensation", compensation } });
        Model model;
        ModelObject *object = model.add_object();
        const TriangleMesh mesh = Test::mesh(TestMesh::cube_with_hole);
        object->add_volume(mesh);
        const BoundingBoxf3 bbox = mesh.bounding_box();
        TriangleMesh half = Test::mesh(TestMesh::cube_20x20x20);
        half.scale(Vec3f(float(0.5 * bbox.size().x() / 20.), float(bbox.size().y() / 20.), float(bbox.size().z() / 20.)));
        half.translate(bbox.min.cast<float>());
        ModelVolume *modifier = object->add_volume(std::move(half), ModelVolumeType::PARAMETER_MODIFIER);
        modifier->config.set_deserialize_strict("perimeters", "4");
        object->add_instance();
        object->ensure_on_bed();
        model.center_instances_around_point(Vec2d(100, 100));
        Print print;
        print.apply(model, config);
        print.process();
        const PrintObject &po = *print.objects().front();
        const Layer &layer = *po.layers()[po.layers().size() / 2];
        REQUIRE(layer.regions().size() == 2);
        double holes = 0;
        for (const ExPolygon &expoly : layer.lslices)
            for (const Polygon &hole : expoly.holes)
                holes += unscaled(unscaled(std::abs(hole.area())));
        return holes;
    };
    REQUIRE(hole_area(0.) == Approx(100.).margin(1.));
    CHECK(hole_area(0.5) == Approx(9. * 9.).margin(1.));
    CHECK(hole_area(-0.5) == Approx(11. * 11.).margin(1.5));
}
