#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>

#include <cmath>
#include <functional>
#include <limits>
#include <optional>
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
#include "libslic3r/WallLines.hpp"
#include "test_data.hpp"

using namespace Slic3r;
using namespace Slic3r::Test;

// The Line tool of the seam painting (GLGizmoSeam): the lines and walls it finds and what it paints.

namespace {

// The facet whose middle is nearest to a point.
int facet_near(const indexed_triangle_set &its, const Transform3d &trafo, const Vec3d &point)
{
    int    best = -1;
    double best_distance = std::numeric_limits<double>::max();
    for (size_t f = 0; f < its.indices.size(); ++ f) {
        const Vec3d a = trafo * its.vertices[its.indices[f][0]].cast<double>(), b = trafo * its.vertices[its.indices[f][1]].cast<double>(),
                    c = trafo * its.vertices[its.indices[f][2]].cast<double>();
        // Inside the triangle, or nearly.
        const Vec3d  n = (b - a).cross(c - a).normalized();
        const double d = std::abs(n.dot(point - a)) + std::max(0., - n.dot((b - a).cross(point - a))) + std::max(0., - n.dot((c - b).cross(point - b))) +
                         std::max(0., - n.dot((a - c).cross(point - c)));
        if (d < best_distance) {
            best_distance = d;
            best          = int(f);
        }
    }
    return best;
}

double height(const WallLines::Line &line) { return line.empty() ? 0. : line.back().point.z() - line.front().point.z(); }

double painted_area(const TriangleSelector &selector, TriangleStateType state)
{
    double area = 0.;
    const indexed_triangle_set its = selector.get_facets(state);
    for (const stl_triangle_vertex_indices &t : its.indices)
        area += 0.5 * (its.vertices[t[1]] - its.vertices[t[0]]).cross(its.vertices[t[2]] - its.vertices[t[0]]).norm();
    return area;
}

// A 20 x 20 block of 20 mm on a 30 x 30 plate of 5 mm.
indexed_triangle_set stepped_block()
{
    // Two boxes joined by hand: the outline of the plate, the ledge with a square hole, the block.
    indexed_triangle_set out;
    auto ring = [&out](double r, double z) {
        for (const Vec2d &p : { Vec2d(-r, -r), Vec2d(r, -r), Vec2d(r, r), Vec2d(-r, r) })
            out.vertices.emplace_back(float(p.x()), float(p.y()), float(z));
    };
    ring(15., 0.); ring(15., 5.); ring(10., 5.); ring(10., 25.);
    for (int level = 0; level < 3; ++ level)
        for (int i = 0; i < 4; ++ i) {
            const int a = 4 * level + i, b = 4 * level + (i + 1) % 4;
            out.indices.emplace_back(a, b, b + 4);
            out.indices.emplace_back(a, b + 4, a + 4);
        }
    out.indices.emplace_back(0, 2, 1);
    out.indices.emplace_back(0, 3, 2);
    out.indices.emplace_back(12, 13, 14);
    out.indices.emplace_back(12, 14, 15);
    return out;
}

struct Seam { double z; Vec2d point; };

std::vector<Seam> external_perimeter_seams(const std::string &gcode)
{
    std::vector<Seam> seams;
    std::string type;
    double      z = 0.;
    bool        found = false;
    GCodeReader parser;
    parser.parse_buffer(gcode, [&](GCodeReader &self, const GCodeReader::GCodeLine &line) {
        const std::string &raw = line.raw();
        if (boost::starts_with(raw, ";Z:")) {
            z     = std::stod(raw.substr(3));
            found = false;
        } else if (boost::starts_with(raw, ";TYPE:"))
            type = raw.substr(6);
        else if (! found && line.cmd_is("G1") && type == "External perimeter" && line.dist_E(self) > 0 && line.dist_XY(self) > 0) {
            seams.push_back({ z, Vec2d(self.x(), self.y()) });
            found = true;
        }
    });
    return seams;
}

DynamicPrintConfig config_with(const std::string &seam_position)
{
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config_with({
        { "skirts",       0 },
        { "fill_density", "10%" },
        { "layer_height", 0.2 },
        { "perimeters",   2 },
    });
    config.set_deserialize_strict({ { "seam_position", seam_position } });
    return config;
}

// Paint the only part of the model: paint(lines, selector, trafo).
void paint(Model &model, const std::function<void(const WallLines&, TriangleSelector&, const Transform3d&)> &how)
{
    ModelObject      &mo    = *model.objects.front();
    ModelVolume      &part  = *mo.volumes.front();
    const Transform3d trafo = mo.instances.front()->get_transformation().get_matrix() * part.get_matrix();
    TriangleSelector  selector(part.mesh());
    how(WallLines(part.mesh().its, trafo), selector, trafo);
    part.seam_facets.set(selector);
}

} // namespace

TEST_CASE("Seam lines: the corner near the cursor, else straight up", "[SeamWallLines]")
{
    const indexed_triangle_set cube = its_make_cube(20., 20., 20.);
    // Also mirrored, scaled and turned.
    Transform3d trafo = Transform3d::Identity();
    SECTION("as is") {}
    SECTION("placed") { trafo = Geometry::translation_transform({ 100., 50., 3. }) * Geometry::scale_transform({ 1., 1., 2. }); }
    SECTION("mirrored") { trafo = Geometry::scale_transform({ -1., 1., 1. }); }
    const WallLines lines(cube, trafo);
    const double    full = (trafo.linear() * Vec3d(0., 0., 20.)).z();

    // Front side, 1 mm from its left corner.
    const Vec3d near_corner = trafo * Vec3d(1., 0., 8.);
    const int   f           = facet_near(cube, trafo, near_corner);
    const WallLines::Line corner = lines.corner_line(f, near_corner, 2., 30.);
    REQUIRE(corner.size() == 2);
    CHECK((corner.front().point - trafo * Vec3d(0., 0., 0.)).norm() < 1e-4);
    CHECK((corner.back().point - trafo * Vec3d(0., 0., 20.)).norm() < 1e-4);
    // Too far from it, or not a corner.
    CHECK(lines.corner_line(f, near_corner, 0.5, 30.).empty());
    CHECK(lines.corner_line(f, near_corner, 2., 95.).empty());

    const WallLines::Line straight = lines.straight_line(f, near_corner);
    REQUIRE(straight.size() >= 2);
    CHECK(std::abs(height(straight) - full) < 1e-4);
    for (const WallLines::LinePoint &p : straight)
        CHECK((p.point - near_corner).head<2>().norm() < 1e-4);

    // Max height: centered on the cursor, within the line.
    const WallLines::Line part = clip_line_height(straight, near_corner.z(), 5.);
    CHECK(std::abs(height(part) - 5.) < 1e-6);
    CHECK(std::abs(part.front().point.z() - (near_corner.z() - 2.5)) < 1e-6);
    const WallLines::Line low = clip_line_height(straight, straight.front().point.z() + 1., 5.);
    CHECK(std::abs(low.front().point.z() - straight.front().point.z()) < 1e-6);
    CHECK(std::abs(height(low) - 5.) < 1e-6);

    // The top is not a wall.
    const Vec3d top = trafo * Vec3d(8., 9., 20.);
    CHECK(lines.straight_line(facet_near(cube, trafo, top), top).empty());
    CHECK(lines.wall(facet_near(cube, trafo, top), 30.).facets.empty());

    // The wall between two corners: one side.
    const WallLines::Wall wall = lines.wall(f, 30.);
    CHECK(wall.facets.size() == 2);
    CHECK_FALSE(wall.closed);
}

TEST_CASE("Seam lines: stop at a ledge", "[SeamWallLines]")
{
    const indexed_triangle_set block = stepped_block();
    REQUIRE(its_num_open_edges(block) == 0);
    const Transform3d trafo = Transform3d::Identity();
    const WallLines   lines(block, trafo);
    const Vec3d low(-15., 3., 2.), high(-10., 3., 12.), corner(-10., 9.5, 12.);
    const WallLines::Line below = lines.straight_line(facet_near(block, trafo, low), low), above = lines.straight_line(facet_near(block, trafo, high), high),
                          edge  = lines.corner_line(facet_near(block, trafo, corner), corner, 1., 30.);
    CHECK(std::abs(height(below) - 5.) < 1e-4);
    CHECK(std::abs(height(above) - 20.) < 1e-4);
    CHECK(std::abs(height(edge) - 20.) < 1e-4);
    CHECK(lines.wall(facet_near(block, trafo, high), 30.).facets.size() == 2);
}

TEST_CASE("Seam lines: a round part has no corners", "[SeamWallLines]")
{
    // A cone: the line follows its slope.
    const indexed_triangle_set cone  = its_make_frustum(10., 20.);
    const indexed_triangle_set round = its_make_cylinder(10., 20.);
    const Transform3d          trafo = Transform3d::Identity();
    for (const indexed_triangle_set *its : { &cone, &round }) {
        const WallLines lines(*its, trafo);
        // The middle of a side facet.
        int f = -1;
        Vec3d point;
        for (size_t i = 0; i < its->indices.size() && f < 0; ++ i) {
            const Vec3f a = its->vertices[its->indices[i][0]], b = its->vertices[its->indices[i][1]], c = its->vertices[its->indices[i][2]];
            const Vec3f n = (b - a).cross(c - a).normalized();
            if (std::abs(n.z()) < 0.8f && n.x() > 0.5f) {
                f     = int(i);
                point = ((a + b + c) / 3.f).cast<double>();
            }
        }
        REQUIRE(f >= 0);
        CHECK(lines.corner_line(f, point, 5., 30.).empty());
        const WallLines::Line line = lines.straight_line(f, point);
        CHECK(height(line) > 19.);
        CHECK(lines.wall(f, 30.).closed);

        const WallLines::Strip strip = lines.strip(f, point, 4., line.front().point.z(), line.back().point.z());
        const indexed_triangle_set area = lines.strip_mesh(strip);
        double strip_area = 0.;
        for (const stl_triangle_vertex_indices &t : area.indices)
            strip_area += 0.5 * (area.vertices[t[1]] - area.vertices[t[0]]).cross(area.vertices[t[2]] - area.vertices[t[0]]).norm();
        const TriangleMesh mesh(*its);
        TriangleSelector   selector(mesh);
        lines.paint_strip(selector, strip, TriangleStateType::BLOCKER);
        // What is painted is what is shown, on one side of the part only (4 mm x about 20 mm).
        if (its == &round) {
            CHECK(std::abs(strip_area - 82.) < 5.);
        }
        CHECK(painted_area(selector, TriangleStateType::BLOCKER) > 0.8 * strip_area);
        CHECK(painted_area(selector, TriangleStateType::BLOCKER) < 1.05 * strip_area);
    }
}

TEST_CASE("Seam lines: the flat side of a box with rounded corners", "[SeamWallLines]")
{
    // 30 x 20 mm, corners of 3 mm radius in 10 degree steps, 10 mm high.
    indexed_triangle_set box;
    const int            steps = 9, n = 4 * (steps + 1);
    for (double z : { 0., 10. })
        for (int corner = 0; corner < 4; ++ corner)
            for (int i = 0; i <= steps; ++ i) {
                const double a = 0.5 * PI * (corner + double(i) / steps);
                box.vertices.emplace_back(float((corner == 0 || corner == 3 ? 12. : -12.) + 3. * std::cos(a)), float((corner < 2 ? 7. : -7.) + 3. * std::sin(a)), float(z));
            }
    for (int i = 0; i < n; ++ i) {
        const int j = (i + 1) % n;
        box.indices.emplace_back(i, j, n + j);
        box.indices.emplace_back(i, n + j, n + i);
    }
    for (int i = 1; i + 1 < n; ++ i) {
        box.indices.emplace_back(0, i + 1, i);
        box.indices.emplace_back(n, n + i, n + i + 1);
    }
    REQUIRE(its_num_open_edges(box) == 0);
    const Transform3d trafo = Transform3d::Identity();
    const WallLines   lines(box, trafo);
    const Vec3d       front(2., -10., 5.);
    const int         f = facet_near(box, trafo, front);
    CHECK(lines.wall(f, 30.).closed);
    // The 24 mm wide flat side only.
    const std::vector<int> side = lines.flat_side(f, front, 5.);
    CHECK(side.size() == 2);
    CHECK(lines.flat_side(f, front, 25.).empty());
    // A facet of the rounding is too narrow.
    const Vec3d rounding(12. + 3. * std::cos(PI / 4.), 7. + 3. * std::sin(PI / 4.), 5.);
    CHECK(lines.flat_side(facet_near(box, trafo, rounding), rounding, 5.).empty());
    // The whole rounding, its middle is the line.
    const std::optional<WallLines::Rounding> corner = lines.rounding(facet_near(box, trafo, rounding), rounding, 1., 30.);
    REQUIRE(corner);
    CHECK(corner->hit);
    CHECK(corner->facets.size() == 2 * steps);
    CHECK(std::abs(corner->width - 1.5 * PI) < 0.1);
    CHECK(height(corner->middle) > 9.7);
    for (const WallLines::LinePoint &p : corner->middle)
        CHECK((p.point - rounding).head<2>().norm() < 0.05);
    CHECK_FALSE(lines.rounding(f, front, 1., 30.));
}

namespace {

// A wall 1.8 mm thick with round ends (0.8 mm radius) that lean back in a curve, like the arms of a bracket.
// steps = pieces of a quarter of the end, 1 = a chamfer.
struct Arm
{
    static constexpr double Height = 40., Back = 40., Thickness = 1.8, Radius = 0.8;
    static double front(double z) { return 0.01 * z * z; }

    // Like a quarter of a circle: nearly flat at the top, some mm per layer.
    static double front_flat_top(double z) { return 30. * (1. - std::sqrt(std::max(0., 1. - z * z / (Height * Height)))); }

    explicit Arm(int steps, double (*front)(double) = Arm::front)
    {
        std::vector<Vec2d> end;
        for (int side : { -1, 1 })
            for (int i = 0; i <= steps; ++ i) {
                const double a = 0.5 * PI * (side < 0 ? double(i) / steps : 1. - double(i) / steps);
                end.emplace_back(side * (0.5 * Thickness - Radius + Radius * std::cos(a)), Radius * (1. - std::sin(a)));
            }
        const int n = int(2 * end.size()), levels = 80;
        for (int level = 0; level <= levels; ++ level) {
            const double z = Height * level / levels;
            for (const Vec2d &p : end)
                its.vertices.emplace_back(float(p.x()), float(front(z) + p.y()), float(z));
            for (const Vec2d &p : end)
                its.vertices.emplace_back(float(- p.x()), float(Back - p.y()), float(z));
        }
        for (int level = 0; level < levels; ++ level)
            for (int i = 0; i < n; ++ i) {
                const int a = n * level + i, b = n * level + (i + 1) % n;
                its.indices.emplace_back(a, b, b + n);
                its.indices.emplace_back(a, b + n, a + n);
            }
        for (int i = 1; i + 1 < n; ++ i) {
            its.indices.emplace_back(0, i + 1, i);
            its.indices.emplace_back(n * levels, n * levels + i, n * levels + i + 1);
        }
        end_facets = 2 * levels * (2 * steps + 1);
    }
    indexed_triangle_set its;
    // Of the front end.
    size_t               end_facets;
};

} // namespace

TEST_CASE("Seam lines: the rounded end of a thin leaning wall", "[SeamWallLines]")
{
    const int steps = GENERATE(1, 2, 20);
    INFO("steps " << steps);
    const Arm         arm(steps);
    REQUIRE(its_num_open_edges(arm.its) == 0);
    const Transform3d trafo = Geometry::translation_transform({ 100., 50., 0. });
    const WallLines   lines(arm.its, trafo);
    const double      z     = 25.;
    // On the end, half way between its middle and the side.
    const double      a     = PI / 4.;
    const Vec3d       point = trafo * Vec3d(0.1 + Arm::Radius * std::cos(a), Arm::front(z) + Arm::Radius * (1. - std::sin(a)) + (steps == 1 ? 0.24 : 0.), z);
    const int         f     = facet_near(arm.its, trafo, point);

    const std::optional<WallLines::Rounding> end = lines.rounding(f, point, 1., 30.);
    REQUIRE(end);
    CHECK(end->hit);
    CHECK(end->facets.size() == arm.end_facets);
    CHECK(end->width > 2.);
    CHECK(end->width < 3.);
    CHECK(height(end->middle) > Arm::Height - 0.3);
    for (const WallLines::LinePoint &p : end->middle) {
        CHECK(std::abs(p.point.x() - 100.) < 0.03);
        CHECK(std::abs(p.point.y() - 50. - Arm::front(p.point.z())) < 0.03);
    }
    // The line through the point stays that far from the middle.
    CHECK(height(end->through) > Arm::Height - 0.3);
    for (const WallLines::LinePoint &p : end->through)
        CHECK(std::abs(p.point.x() - point.x()) < 0.1);

    // A piece of the end is no flat side, however long it is up the slope.
    CHECK(lines.flat_side(f, point, 5.).empty());
    // From the side: near the end only, and not on it.
    const Vec3d side = trafo * Vec3d(0.9, Arm::front(z) + 2., z);
    const std::optional<WallLines::Rounding> near_end = lines.rounding(facet_near(arm.its, trafo, side), side, 2., 30.);
    REQUIRE(near_end);
    CHECK_FALSE(near_end->hit);
    const Vec3d far_side = trafo * Vec3d(0.9, Arm::front(z) + 8., z);
    CHECK_FALSE(lines.rounding(facet_near(arm.its, trafo, far_side), far_side, 2., 30.));
}

TEST_CASE("Seam lines: the seam on the rounded end of a thin leaning wall", "[SeamWallLines]")
{
    const std::string seam_position = GENERATE("aligned", "rear", "nearest");
    const int         steps         = GENERATE(1, 20);
    const bool        block         = GENERATE(false, true);
    INFO("seam_position " << seam_position << ", steps " << steps << ", block " << block);

    DynamicPrintConfig config = config_with(seam_position);
    const Arm arm(steps);
    Print     print;
    Model     model;
    init_print({ TriangleMesh(arm.its) }, print, model, config);
    Transform3d place;
    paint(model, [&](const WallLines &lines, TriangleSelector &selector, const Transform3d &trafo) {
        const indexed_triangle_set &its = model.objects.front()->volumes.front()->mesh().its;
        // The mesh in the model is moved.
        place = trafo * Geometry::translation_transform((its.vertices.front() - arm.its.vertices.front()).cast<double>());
        const Vec3d point = place * Vec3d(0., Arm::front(20.), 20.);
        const std::optional<WallLines::Rounding> end = lines.rounding(facet_near(its, trafo, point), point, 1., 30.);
        REQUIRE(end);
        if (block) {
            for (int f : end->facets)
                selector.remap_facet(f, { { TriangleStateType::NONE, TriangleStateType::BLOCKER } });
        } else
            lines.paint_line(selector, end->middle, 0.2, TriangleStateType::ENFORCER);
    });
    print.apply(model, config);
    const std::vector<Seam> seams = external_perimeter_seams(gcode(print));
    REQUIRE(seams.size() > 100);
    size_t off = 0;
    for (const Seam &seam : seams) {
        const Vec2d  at  = (place * Vec3d(0., Arm::front(seam.z - 0.1), 0.)).head<2>();
        const double d   = (seam.point - at).norm();
        if (block ? seam.point.y() < at.y() + 0.6 : d > 0.5)
            ++ off;
    }
    INFO(off << " of " << seams.size() << " seams off");
    // The first and last layers may be beyond the ends of the line.
    CHECK(off <= 2);
}

TEST_CASE("Seam lines: two painted ends of a wall, one nearly flat at the top", "[SeamWallLines]")
{
    const int steps = GENERATE(1, 20);
    INFO("steps " << steps);
    DynamicPrintConfig config = config_with("aligned");
    const Arm   arm(steps, Arm::front_flat_top);
    Print       print;
    Model       model;
    init_print({ TriangleMesh(arm.its) }, print, model, config);
    Transform3d place;
    paint(model, [&](const WallLines &lines, TriangleSelector &selector, const Transform3d &trafo) {
        const indexed_triangle_set &its = model.objects.front()->volumes.front()->mesh().its;
        place = trafo * Geometry::translation_transform((its.vertices.front() - arm.its.vertices.front()).cast<double>());
        for (double y : { Arm::front_flat_top(20.), Arm::Back }) {
            const Vec3d point = place * Vec3d(0., y, 20.);
            const std::optional<WallLines::Rounding> end = lines.rounding(facet_near(its, trafo, point), point, 1., 30.);
            REQUIRE(end);
            // To the end of the edge.
            CHECK((place.inverse() * end->middle.back().point).z() > Arm::Height - 0.1);
            lines.paint_line(selector, end->middle, 0.2, TriangleStateType::ENFORCER);
        }
    });
    print.apply(model, config);
    const std::vector<Seam> seams = external_perimeter_seams(gcode(print));
    REQUIRE(seams.size() > 190);
    // The seam stays on one of the two lines all the way.
    size_t front = 0, back = 0;
    for (const Seam &seam : seams) {
        const double z = std::max(0., seam.z - 0.1);
        front += (seam.point - (place * Vec3d(0., Arm::front_flat_top(z), 0.)).head<2>()).norm() < 0.7;
        back  += (seam.point - (place * Vec3d(0., Arm::Back, 0.)).head<2>()).norm() < 0.7;
    }
    INFO("front " << front << ", back " << back << " of " << seams.size());
    CHECK(std::max(front, back) >= seams.size() - 2);
}

TEST_CASE("Seam lines: two painted corners with a seam attractor in the middle between them", "[SeamWallLines]")
{
    const std::string seam_position = GENERATE("aligned", "rear");
    // In X from the middle between the two corners: equally far, or clearly nearer to the right one.
    const double      offset        = GENERATE(0., 0.02, 3.);
    INFO("seam_position " << seam_position << ", offset " << offset);
    DynamicPrintConfig config = config_with(seam_position);
    Print print;
    Model model;
    init_print({ TestMesh::cube_20x20x20 }, print, model, config);
    ModelObject        &object = *model.objects.front();
    const BoundingBoxf3 bb     = object.instance_bounding_box(0);
    paint(model, [&](const WallLines &lines, TriangleSelector &selector, const Transform3d &trafo) {
        for (double x : { bb.min.x() + 0.5, bb.max.x() - 0.5 }) {
            const Vec3d point(x, bb.min.y(), bb.center().z());
            const int   f = facet_near(object.volumes.front()->mesh().its, trafo, point);
            lines.paint_line(selector, lines.corner_line(f, point, 1., 30.), 0.2, TriangleStateType::ENFORCER);
        }
    });
    // Leaning a bit from one side to the other over the height, as rounding errors would.
    ModelVolume *attractor = object.add_volume(TriangleMesh(its_make_cylinder(2., 30.)), ModelVolumeType::SEAM_POSITION_CENTER_Z);
    attractor->set_transformation(object.volumes.front()->get_matrix() * Geometry::translation_transform(
        object.volumes.front()->mesh().bounding_box().center() + Vec3d(offset, 0., 0.)) * Geometry::rotation_transform(0.01 * Vec3d::UnitY()) *
        Geometry::translation_transform(- attractor->mesh().bounding_box().center()));
    print.apply(model, config);
    const std::vector<Seam> seams = external_perimeter_seams(gcode(print));
    REQUIRE(seams.size() > 90);
    size_t left = 0, right = 0;
    for (const Seam &seam : seams) {
        left  += (seam.point - Vec2d(bb.min.x(), bb.min.y())).norm() < 0.8;
        right += (seam.point - Vec2d(bb.max.x(), bb.min.y())).norm() < 0.8;
    }
    INFO("left " << left << ", right " << right << " of " << seams.size());
    CHECK((offset > 1. ? right : std::max(left, right)) == seams.size());
}

TEST_CASE("Seam lines: painting and removing", "[SeamWallLines]")
{
    const TriangleMesh cube(its_make_cube(20., 20., 20.));
    const Transform3d  trafo = Geometry::translation_transform({ 100., 50., 0. });
    const WallLines    lines(cube.its, trafo);
    const Vec3d        point = trafo * Vec3d(0.5, 0., 8.);
    const int          f     = facet_near(cube.its, trafo, point);
    TriangleSelector   selector(cube);

    // In the middle of a large facet: 0.4 mm wide.
    const Vec3d middle = trafo * Vec3d(8., 0., 8.);
    lines.paint_line(selector, clip_line_height(lines.straight_line(facet_near(cube.its, trafo, middle), middle), 8., 6.), 0.2, TriangleStateType::ENFORCER);
    CHECK(painted_area(selector, TriangleStateType::ENFORCER) > 6. * 0.4 * 0.6);
    CHECK(painted_area(selector, TriangleStateType::ENFORCER) < 6.4 * 0.4);

    lines.paint_line(selector, lines.corner_line(f, point, 1., 30.), 0.2, TriangleStateType::ENFORCER);
    const double enforced = painted_area(selector, TriangleStateType::ENFORCER);
    // 20 mm x 0.2 mm on both sides of the corner and the 6 mm x 0.4 mm line, a bit less at the ragged border.
    CHECK(enforced > 8.5);
    CHECK(enforced < 10.6);

    // Blocking the wall keeps the lines on it.
    for (int facet : lines.wall(f, 30.).facets)
        selector.remap_facet(facet, { { TriangleStateType::NONE, TriangleStateType::BLOCKER } });
    CHECK(std::abs(painted_area(selector, TriangleStateType::ENFORCER) - enforced) < 0.01);
    CHECK(std::abs(painted_area(selector, TriangleStateType::BLOCKER) + enforced - 400. - 20. * 0.2) < 1.);

    // The corner line only, from a point beside it.
    CHECK_FALSE(selector.nearest_painted_piece(trafo * Vec3d(4., 0., 15.), trafo, TriangleStateType::ENFORCER, 1.));
    const auto piece = selector.nearest_painted_piece(point, trafo, TriangleStateType::ENFORCER, 1.);
    REQUIRE(piece);
    selector.bucket_fill_select_triangles(piece->center, piece->facet, TriangleSelector::ClippingPlane(), 90.f, 0.f,
                                          TriangleSelector::BucketFillPropagate::YES, TriangleSelector::ForceReselection::YES);
    selector.seed_fill_apply_on_triangles(TriangleStateType::NONE);
    CHECK(painted_area(selector, TriangleStateType::ENFORCER) < 6.4 * 0.4);
    CHECK(painted_area(selector, TriangleStateType::ENFORCER) > 1.);

    for (int facet : lines.wall(f, 30.).facets)
        selector.remap_facet(facet, { { TriangleStateType::BLOCKER, TriangleStateType::NONE } });
    CHECK(painted_area(selector, TriangleStateType::BLOCKER) == 0.);
}

TEST_CASE("Seam lines: the seam follows the painted line", "[SeamWallLines]")
{
    const std::string seam_position = GENERATE("aligned", "rear", "nearest", "random");
    const bool        corner        = GENERATE(true, false);
    INFO("seam_position = " << seam_position << ", corner = " << corner);
    DynamicPrintConfig config = config_with(seam_position);
    Print print;
    Model model;
    init_print({ TestMesh::cube_20x20x20 }, print, model, config);
    const BoundingBoxf3 bb = model.objects.front()->instance_bounding_box(0);
    // The front side: its left corner, or 6 mm from it.
    const Vec3d point(bb.min.x() + (corner ? 0.5 : 6.), bb.min.y(), bb.center().z());
    paint(model, [&](const WallLines &lines, TriangleSelector &selector, const Transform3d &trafo) {
        const int f = facet_near(model.objects.front()->volumes.front()->mesh().its, trafo, point);
        const WallLines::Line line = corner ? lines.corner_line(f, point, 1., 30.) : lines.straight_line(f, point);
        REQUIRE(std::abs(height(line) - 20.) < 0.01);
        lines.paint_line(selector, line, 0.2, TriangleStateType::ENFORCER);
    });
    print.apply(model, config);

    const std::vector<Seam> seams = external_perimeter_seams(gcode(print));
    REQUIRE(seams.size() > 90);
    for (const Seam &seam : seams) {
        INFO("z = " << seam.z << " seam " << seam.point.x() << ", " << seam.point.y());
        // The seam is on the middle of the outer line, half a line width inside.
        CHECK(std::abs(seam.point.y() - bb.min.y()) < 0.5);
        CHECK(std::abs(seam.point.x() - (corner ? bb.min.x() : point.x())) < (corner ? 0.5 : 0.3));
    }
}

TEST_CASE("Seam lines: no seam on a blocked wall", "[SeamWallLines]")
{
    DynamicPrintConfig config = config_with("rear");
    Print print;
    Model model;
    init_print({ TestMesh::cube_20x20x20 }, print, model, config);
    const BoundingBoxf3 bb = model.objects.front()->instance_bounding_box(0);
    const Vec3d point(bb.center().x() + 2., bb.max.y(), bb.center().z());
    paint(model, [&](const WallLines &lines, TriangleSelector &selector, const Transform3d &trafo) {
        for (int facet : lines.wall(facet_near(model.objects.front()->volumes.front()->mesh().its, trafo, point), 30.).facets)
            selector.remap_facet(facet, { { TriangleStateType::NONE, TriangleStateType::BLOCKER } });
    });
    print.apply(model, config);
    const std::vector<Seam> seams = external_perimeter_seams(gcode(print));
    REQUIRE(seams.size() > 90);
    for (const Seam &seam : seams) {
        INFO("z = " << seam.z << " seam " << seam.point.x() << ", " << seam.point.y());
        const bool on_wall = seam.point.y() > bb.max.y() - 0.5 && seam.point.x() > bb.min.x() + 0.6 && seam.point.x() < bb.max.x() - 0.6;
        CHECK_FALSE(on_wall);
    }
}
