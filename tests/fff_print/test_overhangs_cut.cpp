#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include "libslic3r/libslic3r.h"
#include "libslic3r/BoundingBox.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/Config.hpp"
#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/ExtrusionEntityCollection.hpp"
#include "libslic3r/Format/OBJ.hpp"
#include "libslic3r/Geometry.hpp"
#include "libslic3r/MeshBoolean.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/TriangleMesh.hpp"

#include <boost/filesystem.hpp>

#include "test_data.hpp"

using namespace Slic3r;

// Fork (doc section 43): overhangs cut (SuperSlicer overhangs_max_slope, overhangs_bridge_threshold). Model: a 30 x 10 x 30 mm wall with a 12 mm horizontal hole along Y at Z 15
// (tests/data/wall_round_hole.obj, made by Stuff/Scripts/Test models/hole_trail_test.py); on the hole layers the wall is two islands, the
// gap between them is the hole width of the layer.
// Screw holes: tests/data/screw_holes.obj, the block of Stuff/Scripts/Test models/overhang_test.py: for M2, M3, M4, M5, M6 and M8 a counterbore
// (4 mm deep, flat ceiling) in the front row and a bore with a dome narrowing into the hole in the back row, printed from
// below.

namespace {

TriangleMesh wall_with_hole()
{
    TriangleMesh mesh;
    const std::string path = (boost::filesystem::path(TEST_DATA_DIR) / "wall_round_hole.obj").string();
    REQUIRE(load_obj(path.c_str(), &mesh));
    return mesh;
}

struct HoleLayer { double z; double width; };

// Hole width per layer (gap between the two islands of the wall), from the bottom of the hole up to the layer where it
// closes (width 0), in mm.
std::vector<HoleLayer> hole_widths(std::initializer_list<Slic3r::ConfigBase::SetDeserializeItem> items)
{
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({ { "layer_height", "0.2" }, { "first_layer_height", "0.2" }, { "nozzle_diameter", "0.4" } });
    config.set_deserialize_strict(items);
    Print print;
    Model model;
    Test::init_print({ wall_with_hole() }, print, model, config);
    print.process();
    std::vector<HoleLayer> out;
    bool in_hole = false;
    for (const Layer *layer : print.objects().front()->layers()) {
        if (layer->lslices.size() == 2) {
            BoundingBox a = get_extents(layer->lslices[0]), b = get_extents(layer->lslices[1]);
            if (a.min.x() > b.min.x())
                std::swap(a, b);
            out.push_back({ layer->print_z, unscale<double>(b.min.x() - a.max.x()) });
            in_hole = true;
        } else if (in_hole) {
            out.push_back({ layer->print_z, 0. });
            break;
        }
    }
    return out;
}

// Largest narrowing of the hole from one layer to the next one above, above the middle of the hole, the closing layer
// excluded (that one is the bridge).
double max_narrowing(const std::vector<HoleLayer> &layers)
{
    double max = 0;
    for (size_t i = 1; i + 1 < layers.size(); ++ i)
        if (layers[i].z > 15.)
            max = std::max(max, layers[i - 1].width - layers[i].width);
    return max;
}

// Screw sizes: clearance hole d, counterbore / bore D (mm); hole centers X in the model, counterbores at Y 30, domes at
// Y 50; the block is X 0..82.9, Y 20..60, 15 mm high.
struct ScrewHole { const char *name; double d; double D; double x; };
const ScrewHole screw_holes[] = { { "M2", 2.4, 4.4, 6.2 }, { "M3", 3.4, 6.5, 15.65 }, { "M4", 4.5, 8.0, 26.9 },
                                  { "M5", 5.5, 10.0, 39.9 }, { "M6", 6.6, 11.0, 54.4 }, { "M8", 9.0, 15.0, 71.4 } };

void collect_paths(const ExtrusionEntity *entity, std::vector<const ExtrusionPath*> &out)
{
    if (auto *collection = dynamic_cast<const ExtrusionEntityCollection*>(entity)) {
        for (const ExtrusionEntity *e : collection->entities)
            collect_paths(e, out);
    } else if (auto *loop = dynamic_cast<const ExtrusionLoop*>(entity)) {
        for (const ExtrusionPath &path : loop->paths)
            out.push_back(&path);
    } else if (auto *multipath = dynamic_cast<const ExtrusionMultiPath*>(entity)) {
        for (const ExtrusionPath &path : multipath->paths)
            out.push_back(&path);
    } else if (auto *path = dynamic_cast<const ExtrusionPath*>(entity))
        out.push_back(path);
}

struct ScrewHoleLayer {
    double z;
    double overhang_length;  // overhang perimeters within D / 2 + 1 mm of the center, mm
    double overhang_reach;   // farthest point of them from the center, mm
    int    holes;            // holes of the layer within D / 2 of the center
    double hole_width;       // larger of the X and Y sizes of the largest of them, mm
};

// The block sliced with the user's kind of settings (0.2 mm layers, 4 perimeters, 25 % slope, overhang threshold 0); per
// hole the layers from 3 mm up.
std::vector<std::vector<ScrewHoleLayer>> slice_screw_holes(bool domes)
{
    TriangleMesh mesh;
    const std::string path = (boost::filesystem::path(TEST_DATA_DIR) / "screw_holes.obj").string();
    REQUIRE(load_obj(path.c_str(), &mesh));
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({ { "layer_height", "0.2" }, { "first_layer_height", "0.2" }, { "nozzle_diameter", "0.4" },
                                    { "perimeters", "4" }, { "overhangs_max_slope", "25%" }, { "overhangs_threshold", "0%" },
                                    { "fill_density", "15%" } });
    Print print;
    Model model;
    Test::init_print({ std::move(mesh) }, print, model, config);
    print.process();
    const PrintObject &object = *print.objects().front();
    // Model coordinates to the layer's: the first layer is the whole block outline.
    const BoundingBox block = get_extents(object.layers().front()->lslices);
    std::vector<std::vector<ScrewHoleLayer>> out;
    for (const ScrewHole &hole : screw_holes) {
        const Point  center = block.min + Point(scaled<coord_t>(hole.x), scaled<coord_t>((domes ? 50. : 30.) - 20.));
        const double around = hole.D / 2.;
        std::vector<ScrewHoleLayer> layers;
        for (const Layer *layer : object.layers()) {
            if (layer->print_z < 3.)
                continue;
            ScrewHoleLayer l{ layer->print_z, 0., 0., 0, 0. };
            for (const LayerRegion *layerm : layer->regions()) {
                std::vector<const ExtrusionPath*> paths;
                collect_paths(&layerm->perimeters(), paths);
                for (const ExtrusionPath *p : paths)
                    if (p->role() == ExtrusionRole::OverhangPerimeter)
                        for (size_t i = 1; i < p->polyline.size(); ++ i) {
                            const double r = unscale<double>((p->polyline.points[i] - center).cast<double>().norm());
                            if (r < around + 1.) {
                                l.overhang_length += unscale<double>((p->polyline.points[i] - p->polyline.points[i - 1]).cast<double>().norm());
                                l.overhang_reach   = std::max(l.overhang_reach, r);
                            }
                        }
            }
            for (const ExPolygon &island : layer->lslices)
                for (const Polygon &h : island.holes)
                    if (unscale<double>((h.centroid() - center).cast<double>().norm()) < around) {
                        const BoundingBox bb = get_extents(h);
                        ++ l.holes;
                        l.hole_width = std::max(l.hole_width, unscale<double>(std::max(bb.size().x(), bb.size().y())));
                    }
            layers.push_back(l);
        }
        out.push_back(std::move(layers));
    }
    return out;
}

} // namespace

TEST_CASE("Overhangs cut: counterbores M2..M8, the ceiling as sliced, then the round hole", "[OverhangsCut]") {
    // The cut makes no bridges under a hole floating over a void (user, 2026-10-30; "Support floating holes" does, doc
    // section 44): the ceiling is one layer bridged as sliced (before, the cut printed bridges beside the hole, a band
    // across it and a square).
    const auto holes = slice_screw_holes(false);
    for (size_t i = 0; i < holes.size(); ++ i) {
        const ScrewHole &hole = screw_holes[i];
        INFO(hole.name);
        bool ceiling = false;
        for (const ScrewHoleLayer &l : holes[i]) {
            INFO("z " << l.z);
            // From the ceiling up, the model's hole on every layer.
            if (l.z > 4.1) {
                CHECK(l.holes == 1);
                CHECK(std::abs(l.hole_width - hole.d) < 0.1);
            }
            if (l.z < 4.1) {
                // The counterbore: no overhang.
                CHECK(l.overhang_length == 0.);
            } else if (l.z < 4.3) {
                // The ceiling: the hole's perimeters over the void are overhang.
                ceiling = true;
                CHECK(l.overhang_length > 0.);
            } else {
                CHECK(l.overhang_length == 0.);
            }
        }
        CHECK(ceiling);
    }
}

TEST_CASE("Overhangs cut: domes M2..M8 narrow along the slope, no overhang perimeters", "[OverhangsCut]") {
    const auto holes = slice_screw_holes(true);
    for (size_t i = 0; i < holes.size(); ++ i) {
        const ScrewHole &hole = screw_holes[i];
        INFO(hole.name);
        // The dome ends where the sphere of diameter D is as wide as the hole.
        const double top = 4. + std::sqrt(hole.D * hole.D - hole.d * hole.d) / 2.;
        double prev_width = 0.;
        for (const ScrewHoleLayer &l : holes[i]) {
            INFO("z " << l.z);
            // A ring left where the dome closes faster than the slope follows it was a full loop of overhang perimeters.
            CHECK(l.overhang_length == 0.);
            CHECK(l.holes == 1);
            // Narrowing by at most the slope per layer, 0.1 mm a side (a little tolerance for the smoothing).
            if (prev_width > 0.)
                CHECK(prev_width - l.hole_width < 0.2 + 0.05);
            prev_width = l.hole_width;
            if (l.z > top + 2.5)
                CHECK(std::abs(l.hole_width - hole.d) < 0.1);
        }
    }
}

TEST_CASE("Overhangs cut: a round hole narrows by at most the max slope per layer", "[OverhangsCut]") {
    const std::vector<HoleLayer> off = hole_widths({});
    const std::vector<HoleLayer> on  = hole_widths({ { "overhangs_max_slope", "50%" } });   // 0.2 mm of a 0.4 mm nozzle
    REQUIRE(off.size() > 10);
    REQUIRE(on.size() > 10);
    // Without the cut the top of the hole closes faster than 2 x 0.2 mm per layer.
    CHECK(max_narrowing(off) > 0.6);
    // With it, each side moves in by at most 0.2 mm per layer (a little tolerance for the smoothing).
    CHECK(max_narrowing(on) < 0.4 + 0.05);
    // Below the middle of the hole nothing changes.
    for (size_t i = 0; i < std::min(off.size(), on.size()) && off[i].z < 15.; ++ i)
        CHECK(std::abs(off[i].width - on[i].width) < 0.01);
    // The hole is closed by a flat bridge, much wider than the gap the model closes with.
    REQUIRE(on.size() >= 2);
    CHECK(on[on.size() - 2].width > 3.);
}

TEST_CASE("Overhangs cut: no bridges kept with a bridge max length of 0", "[OverhangsCut]") {
    const std::vector<HoleLayer> on = hole_widths({ { "overhangs_max_slope", "50%" }, { "overhangs_bridge_threshold", "0" } });
    REQUIRE(on.size() >= 2);
    // Without bridges the cut goes on to the top: the last open layer is narrow.
    CHECK(on[on.size() - 2].width < 0.4 + 0.05);
    CHECK(max_narrowing(on) < 0.4 + 0.05);
}

TEST_CASE("Overhangs cut: off by default, the slices are unchanged", "[OverhangsCut]") {
    auto defaults = DynamicPrintConfig::full_print_config();
    CHECK(defaults.option<ConfigOptionFloatOrPercent>("overhangs_max_slope")->value == 0.);
    CHECK(defaults.opt_float("overhangs_bridge_threshold") == -1.);
    const std::vector<HoleLayer> a = hole_widths({});
    const std::vector<HoleLayer> b = hole_widths({ { "overhangs_bridge_threshold", "5" } });
    REQUIRE(a.size() == b.size());
    for (size_t i = 0; i < a.size(); ++ i)
        CHECK(a[i].width == b[i].width);
}

namespace {

// tests/data/overhang_flat_cases.obj (Stuff/Scripts/Test models/overhang_flat_test.py): every case of flat and sloped undersides side by
// side; boxes in model coordinates (mm), X0 Y0 X1 Y1. The model starts at 0, 0.
struct FlatCase { const char *name; double x0, y0, x1, y1; };
const FlatCase flat_cases[] = {
    { "chamfer", 36, 0, 52, 10 },  { "lip", 58, 0, 70, 10 },        { "tunnel", 76, 0, 92, 10 },
    { "slope5", 98, 0, 115, 10 },  { "slope_flat", 121, 0, 137, 10 }, { "flat_chamfer", 143, 0, 155, 10 },
    { "counterbore", 22, 16, 38, 32 }, { "mushroom", 44, 16, 60, 32 }, { "u_slope", 66, 16, 90, 38 },
    { "groove", 96, 16, 120, 38 },  { "mixed", 126, 16, 150, 36 },
    { "steep60", 0, 44, 13, 54 },   { "chamfer45", 19, 44, 34, 54 },  { "fillet_ceiling", 40, 44, 56, 54 },
    { "staircase", 62, 44, 74, 54 }, { "thin_lip", 80, 44, 88.25, 54 }, { "arch_tunnel", 94, 44, 110, 54 },
    { "pointed_arch", 116, 44, 132, 54 }, { "corner_ledge", 138, 44, 151, 57 }, { "cone_column", 0, 62, 16, 78 },
    { "blind_pocket", 19, 61, 37, 79 }, { "countersink", 40, 61, 58, 79 }, { "rotated_groove", 62, 62, 93.78, 93.05 },
    { "floating_island", 99.78, 62, 111.78, 68 } };
const FlatCase& flat_case(const std::string &name)
{
    for (const FlatCase &c : flat_cases)
        if (name == c.name)
            return c;
    throw std::runtime_error("no case " + name);
}

struct CaseLayer {
    double z;
    double diff;          // area of the cut layer's difference to the model's (as sliced), mm2
    double excess;        // area of the cut layer sticking out past the cut layer below by more than the slope, mm2
    double model_excess;  // the same for the model (an overhang of the model in this layer), mm2
};

// The model's layers with and without the cut (0.2 mm layers, 0.4 mm nozzle, the user's 35 %: 0.14 mm per layer); per case
// (or a part of it: x0 / x1 within the box), the layers.
struct FlatCasesSliced {
    std::vector<std::pair<double, ExPolygons>> model, cut;
    Point origin;
};

const FlatCasesSliced& flat_cases_sliced()
{
    static FlatCasesSliced out = []() {
        FlatCasesSliced r;
        TriangleMesh mesh;
        const std::string path = (boost::filesystem::path(TEST_DATA_DIR) / "overhang_flat_cases.obj").string();
        REQUIRE(load_obj(path.c_str(), &mesh));
        for (const char *slope : { "0", "35%" }) {
            DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
            config.set_deserialize_strict({ { "layer_height", "0.2" }, { "first_layer_height", "0.2" }, { "nozzle_diameter", "0.4" },
                                            { "perimeters", "2" }, { "fill_density", "15%" }, { "overhangs_max_slope", slope } });
            Print print;
            Model model;
            Test::init_print({ mesh }, print, model, config);
            print.process();
            const PrintObject &object = *print.objects().front();
            r.origin = get_extents(object.layers().front()->lslices).min;
            auto &layers = std::string(slope) == "0" ? r.model : r.cut;
            for (const Layer *layer : object.layers())
                layers.emplace_back(layer->print_z, layer->lslices);
        }
        return r;
    }();
    return out;
}

std::vector<CaseLayer> case_layers(const FlatCase &c, double x0 = 0, double x1 = 1e3)
{
    const FlatCasesSliced &s = flat_cases_sliced();
    REQUIRE(s.model.size() == s.cut.size());
    const Polygon box = BoundingBox(s.origin + Point(scaled<coord_t>(std::max(c.x0 - 1., c.x0 + x0)), scaled<coord_t>(c.y0 - 1.)),
                                    s.origin + Point(scaled<coord_t>(std::min(c.x1 + 1., c.x0 + x1)), scaled<coord_t>(c.y1 + 1.))).polygon();
    const float slope = float(scale_(0.14 + 0.03));
    const auto mm2 = [](const auto &polys) { return Slic3r::area(polys) / (scale_(1.) * scale_(1.)); };
    std::vector<CaseLayer> out;
    ExPolygons model_below, cut_below;
    for (size_t i = 0; i < s.model.size(); ++ i) {
        const ExPolygons model = intersection_ex(s.model[i].second, Polygons{ box });
        const ExPolygons cut   = intersection_ex(s.cut[i].second, Polygons{ box });
        CaseLayer l{ s.model[i].first, mm2(xor_ex(model, cut)), 0., 0. };
        if (i > 0) {
            l.excess       = mm2(diff_ex(cut, offset_ex(cut_below, slope)));
            l.model_excess = mm2(diff_ex(model, offset_ex(model_below, slope)));
        }
        out.push_back(l);
        model_below = model;
        cut_below   = cut;
    }
    return out;
}

// Flat undersides: every layer as sliced.
void check_as_sliced(const std::vector<CaseLayer> &layers, double from_z = 0)
{
    for (const CaseLayer &l : layers)
        if (l.z > from_z + 1e-3) {
            INFO("z " << l.z);
            CHECK(l.diff < 0.2);
        }
}

} // namespace

TEST_CASE("Overhangs cut: flat undersides are left as sliced", "[OverhangsCut]") {
    // A flat face of the model is not a slope: nothing to make steeper (user, 2026-11-15, the groove of SideSupport_A).
    for (const char *name : { "groove", "lip", "tunnel", "mushroom", "counterbore", "staircase", "blind_pocket", "rotated_groove",
                              "corner_ledge", "floating_island" }) {
        INFO(name);
        const auto layers = case_layers(flat_case(name));
        // The case has a flat overhang ...
        CHECK(std::any_of(layers.begin(), layers.end(), [](const CaseLayer &l) { return l.model_excess > 1.; }));
        // ... left as sliced.
        check_as_sliced(layers);
    }
}

TEST_CASE("Overhangs cut: regular overhangs (not holes) are left as sliced", "[OverhangsCut]") {
    // User, 2026-11-16: the cut is for horizontal holes, arch tunnels and domes only. Chamfers, ledges on a slope, a slot
    // whose walls lean in but stay open, a column flaring out, a countersink, a fillet, a slope and a ledge together.
    for (const char *name : { "chamfer", "slope5", "u_slope", "chamfer45", "cone_column", "countersink", "fillet_ceiling",
                              "slope_flat", "flat_chamfer", "mixed" }) {
        INFO(name);
        const auto layers = case_layers(flat_case(name));
        // The case has an overhang past the slope ...
        CHECK(std::any_of(layers.begin(), layers.end(), [](const CaseLayer &l) { return l.model_excess > 0.3; }));
        // ... left as sliced.
        check_as_sliced(layers);
    }
}

TEST_CASE("Overhangs cut: steep slopes, thin lips, arches", "[OverhangsCut]") {
    SECTION("a 60 degree slope (steeper than the max slope) and a 0.25 mm lip: (almost) nothing cut") {
        check_as_sliced(case_layers(flat_case("steep60")));
        // Not wider than two slope steps: left to the cut, which trims its first layer by about 0.11 mm along its 10 mm;
        // full from the next layer on.
        int trimmed = 0;
        for (const CaseLayer &l : case_layers(flat_case("thin_lip"))) {
            INFO("z " << l.z);
            CHECK(l.diff < 1.5);
            trimmed += l.diff > 0.2;
        }
        CHECK(trimmed <= 1);
    }
    SECTION("round and pointed arch tunnels: cut from bottom to top, closed by a bridge at Z 7.2") {
        // User's screenshot 2026-11-16: only the top of the arches was cut, their lower half still stepped 0.2 mm per layer.
        for (const char *name : { "arch_tunnel", "pointed_arch" }) {
            INFO(name);
            const auto layers = case_layers(flat_case(name));
            CHECK(std::any_of(layers.begin(), layers.end(), [](const CaseLayer &l) { return l.diff > 1.; }));
            for (const CaseLayer &l : layers)
                if (l.z < 7.1) {
                    INFO("z " << l.z);
                    CHECK(l.excess < 0.3);
                }
        }
    }
}

TEST_CASE("Overhangs cut: a chamfer under a box hanging off a wall is not a hole, as sliced", "[OverhangsCut]") {
    // User, 2026-11-16 (Raiser.stl): a box hanging off a wall, its underside a 45 degree chamfer, a pocket in it from the top
    // whose floor is 1 mm above the chamfer, 2 mm from the box's face. The chamfer was cut ("it's a regular overhang, it
    // should NOT have been cut at all"), and the strip the cut still owed touched the pocket, an "open hole", and was put
    // back in one layer as a bridge with overhang perimeters along the face. Now: no hole, every layer as sliced.
    // Model (mm): wall X 0..30, Y 0..3, Z 0..20; chamfer from Y 3 at Z 5 to Y 13 at Z 15, face Y 13 up to Z 20; pocket
    // X 8..22, Y 4..11 from Z 16 up. Convex pieces, overlapping.
    const auto piece = [](std::initializer_list<Vec3f> pts) { return its_convex_hull(std::vector<Vec3f>(pts)); };
    const auto box   = [&piece](float x0, float y0, float z0, float x1, float y1, float z1) {
        return piece({ { x0, y0, z0 }, { x1, y0, z0 }, { x1, y1, z0 }, { x0, y1, z0 }, { x0, y0, z1 }, { x1, y0, z1 }, { x1, y1, z1 }, { x0, y1, z1 } });
    };
    indexed_triangle_set its = box(0, 0, 0, 30, 3, 20);
    its_merge(its, piece({ { 0, 2.5f, 4.5f }, { 30, 2.5f, 4.5f }, { 0, 13, 15 }, { 30, 13, 15 }, { 0, 13, 16 }, { 30, 13, 16 }, { 0, 2.5f, 16 }, { 30, 2.5f, 16 } }));
    its_merge(its, box(0, 2.5f, 16, 8, 13, 20));
    its_merge(its, box(22, 2.5f, 16, 30, 13, 20));
    its_merge(its, box(7.5f, 2.5f, 16, 22.5f, 4, 20));
    its_merge(its, box(7.5f, 11, 16, 22.5f, 13, 20));
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({ { "layer_height", "0.2" }, { "first_layer_height", "0.2" }, { "nozzle_diameter", "0.4" },
                                    { "perimeters", "2" }, { "fill_density", "15%" }, { "overhangs_max_slope", "35%" } });
    Print print;
    Model model;
    Test::init_print({ TriangleMesh(std::move(its)) }, print, model, config);
    print.process();
    const PrintObject &object = *print.objects().front();
    // Y of the face per layer, from the wall's back (Y 0, the first layer is the wall alone).
    const coord_t back = get_extents(object.layers().front()->lslices).min.y();
    bool pocket = false;
    for (const Layer *layer : object.layers()) {
        const double face = unscale<double>(get_extents(layer->lslices).max.y() - back);
        // The model's face at the middle of the layer: the wall (Y 3), the chamfer (Y = Z - 2), the box (Y 13).
        const double z     = layer->print_z - 0.1;
        const double model_face = std::clamp(z - 2., 3., 13.);
        INFO("z " << layer->print_z << " face " << face << " model " << model_face);
        CHECK(std::abs(face - model_face) < 0.05);
        for (const ExPolygon &island : layer->lslices)
            pocket |= ! island.holes.empty();
    }
    // The model is as described: the pocket is a hole of the layers.
    CHECK(pocket);
}

TEST_CASE("Overhangs cut: an arm leaning towards a wall is not an arch, as sliced", "[OverhangsCut]") {
    // Torture tests, 2026-12-24: the arm closes over the gap to the wall by itself as it rises, so it was taken for an arch and cut
    // back to a stump. An arch closes from both sides. Arm 8 x 8 mm from the plate, 14 mm high; wall 12 mm behind its end.
    const auto piece = [](std::initializer_list<Vec3f> pts) { return its_convex_hull(std::vector<Vec3f>(pts)); };
    const auto lean  = [&piece](float x0, float x1, float x0_top, float x1_top, float z0, float z1) {
        return piece({ { x0, 0, z0 }, { x1, 0, z0 }, { x1, 8, z0 }, { x0, 8, z0 }, { x0_top, 0, z1 }, { x1_top, 0, z1 }, { x1_top, 8, z1 }, { x0_top, 8, z1 } });
    };
    const auto areas = [](const indexed_triangle_set &its, const char *slope) {
        DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
        config.set_deserialize_strict({ { "layer_height", "0.2" }, { "first_layer_height", "0.2" }, { "nozzle_diameter", "0.4" },
                                        { "perimeters", "2" }, { "fill_density", "15%" }, { "overhangs_max_slope", slope } });
        Print print;
        Model model;
        Test::init_print({ TriangleMesh(its) }, print, model, config);
        print.process();
        std::vector<double> out;
        for (const Layer *layer : print.objects().front()->layers())
            out.emplace_back(Slic3r::area(layer->lslices) * SCALING_FACTOR * SCALING_FACTOR);
        return out;
    };
    for (const float dx : { 14.f, 24.25f }) {
        INFO("arm leaning over by " << dx << " mm in 14 mm");
        indexed_triangle_set its = lean(-4, 24 + dx, -4, 24 + dx, 0, 1);
        its_merge(its, lean(0, 8, dx, dx + 8, 0.5f, 14.5f));
        its_merge(its, lean(20 + dx, 24 + dx, 20 + dx, 24 + dx, 0.5f, 14.5f));
        const std::vector<double> model = areas(its, "0"), cut = areas(its, "35%");
        REQUIRE(model.size() == cut.size());
        for (size_t i = 0; i < model.size(); ++ i) {
            INFO("layer " << i);
            CHECK(std::abs(model[i] - cut[i]) < 0.01);
        }
    }
    // Two arms leaning towards each other are an arch: cut.
    indexed_triangle_set its = lean(-4, 44, -4, 44, 0, 1);
    its_merge(its, lean(0, 8, 14, 22, 0.5f, 14.5f));
    its_merge(its, lean(32, 40, 18, 26, 0.5f, 14.5f));
    const std::vector<double> model = areas(its, "0"), cut = areas(its, "35%");
    CHECK(cut[cut.size() / 2] < model[model.size() / 2] - 5.);
}

TEST_CASE("Overhangs cut: a slanted hole is left as sliced", "[OverhangsCut]") {
    // User, 2026-11-21 (ExitModule_+Y): a 6 mm hole rising at about 25 degrees was cut into ragged ends, slivers and a pocket
    // closed by a bridge; only holes close to horizontal are cut. Model: a 50 x 20 x 32 mm block, a 6 mm hole along X rising
    // at 25 degrees, through both X faces; in the middle layers the hole is an enclosed ellipse moving along X, above them it
    // is open at the -X face.
    TriangleMesh block(its_make_cube(50., 20., 32.));
    TriangleMesh hole(its_make_cylinder(3., 80., 2. * PI / 64.));
    const double tilt = 25. * PI / 180.;
    const Vec3d  dir(- std::cos(tilt), 0., std::sin(tilt));
    const Vec3d  start = Vec3d(45., 10., 6.) - 20. * dir;
    hole.transform(Geometry::assemble_transform(start, Vec3d(0., - (0.5 * PI - tilt), 0.)));
    MeshBoolean::cgal::minus(block, hole);
    std::vector<std::vector<ExPolygons>> layers;
    for (const char *slope : { "0", "35%" }) {
        DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
        config.set_deserialize_strict({ { "layer_height", "0.2" }, { "first_layer_height", "0.2" }, { "nozzle_diameter", "0.4" },
                                        { "perimeters", "2" }, { "fill_density", "15%" }, { "overhangs_max_slope", slope } });
        Print print;
        Model model;
        Test::init_print({ block }, print, model, config);
        print.process();
        layers.emplace_back();
        for (const Layer *layer : print.objects().front()->layers())
            layers.back().push_back(layer->lslices);
    }
    REQUIRE(layers[0].size() == layers[1].size());
    const auto mm2 = [](const auto &polys) { return Slic3r::area(polys) / (scale_(1.) * scale_(1.)); };
    bool enclosed = false, overhang = false;
    for (size_t i = 1; i < layers[0].size(); ++ i) {
        for (const ExPolygon &island : layers[0][i])
            enclosed |= ! island.holes.empty();
        // The model: the hole moves by about 0.43 mm per layer, past the slope.
        overhang |= mm2(diff_ex(layers[0][i], offset_ex(layers[0][i - 1], float(scale_(0.17))))) > 0.3;
        INFO("layer " << i);
        // As sliced; the layer where the hole's mouth on the +X face closes over (its two horns face each other like an
        // arch) is trimmed by about 0.4 mm2. Cut, the layers of the moving ellipse differed by 1.4 to 3.5 mm2 each.
        CHECK(mm2(xor_ex(layers[0][i], layers[1][i])) < 0.5);
    }
    CHECK(enclosed);
    CHECK(overhang);
}

TEST_CASE("Overhangs cut: an object that slices to nothing", "[OverhangsCut]") {
    // The base plate the adaptive PA calibration builds its objects on (0.3 x 0.3 x 0.025 mm): no layer. slice_volumes() deleted
    // the empty layers and the cut read the first one of the emptied vector (crash, 2026-11-05).
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({ { "layer_height", "0.2" }, { "first_layer_height", "0.2" }, { "overhangs_max_slope", "50%" } });
    // PrusaSlicer's own error for it, not a crash.
    Print print;
    Model model;
    Test::init_print({ TriangleMesh(its_make_cube(0.3, 0.3, 0.025)) }, print, model, config);
    CHECK_THROWS_WITH(print.process(), Catch::Matchers::ContainsSubstring("No layers were detected"));
}

TEST_CASE("Overhangs cut: the top of a counterbore along Y open on the face, no bridges across corners", "[OverhangsCut][OverhangsCutCorners][OverhangsCutClosing]") {
    // User, 2026-12-27 (Banister2StudShort): a 10 mm counterbore along Y with a rounded mouth, 4 mm deep from the face of the
    // part, 1.25 mm from its side, then a 5.4 mm hole. In the layer before the model closes over the counterbore, the ceiling
    // the cut still owed on each side of the gap is anchored on its side and the far end only; lines across those corners were
    // kept as bridges (triangles), and the next layer closed in diagonal pieces with small holes. Model: a 21.25 x 12 x 20 mm
    // block, the counterbore (radius 5, Y 0..4, its mouth widened by a 45 degree cone to radius 5.9 on the face) and the hole
    // (radius 2.7, through) along Y at X 6.25, Z 9; the layers of the user's profile.
    TriangleMesh block(its_make_cube(21.25, 12., 20.));
    {
        // (A full turn of 2 pi / 64 steps would repeat the first point of the cone, CGAL refuses the mesh.)
        TriangleMesh mouth(its_make_cone(6.4, 6.4, 2. * PI / 63.9));
        mouth.transform(Geometry::assemble_transform(Vec3d(6.25, -0.5, 9.), Vec3d(-0.5 * PI, 0., 0.)));
        MeshBoolean::cgal::minus(block, mouth);
    }
    for (const auto &[radius, length] : { std::pair{ 5., 4. }, std::pair{ 2.7, 14. } }) {
        TriangleMesh hole(its_make_cylinder(radius, length + 1., 2. * PI / 64.));
        hole.transform(Geometry::assemble_transform(Vec3d(6.25, -1., 9.), Vec3d(-0.5 * PI, 0., 0.)));
        MeshBoolean::cgal::minus(block, hole);
    }
    std::vector<std::vector<ExPolygons>> layers;
    std::vector<double> print_z;
    Point origin;
    for (const char *slope : { "0", "35%" }) {
        DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
        config.set_deserialize_strict({ { "layer_height", "0.26" }, { "first_layer_height", "0.25" }, { "nozzle_diameter", "0.4" },
                                        { "perimeters", "2" }, { "fill_density", "15%" }, { "overhangs_max_slope", slope } });
        Print print;
        Model model;
        Test::init_print({ block }, print, model, config);
        print.process();
        layers.emplace_back();
        print_z.clear();
        for (const Layer *layer : print.objects().front()->layers()) {
            layers.back().push_back(layer->lslices);
            print_z.push_back(layer->print_z);
        }
        origin = get_extents(print.objects().front()->layers().front()->lslices).min;
    }
    REQUIRE(layers[0].size() == layers[1].size());
    const auto mm2 = [](const auto &polys) { return Slic3r::area(polys) / (scale_(1.) * scale_(1.)); };
    // The middle of the counterbore's ceiling.
    const Point middle = origin + Point(scaled<coord_t>(6.25), scaled<coord_t>(2.));
    size_t cut_layers = 0, gap_layers = 0, closing = 0;
    for (size_t i = 1; i < layers[0].size(); ++ i) {
        if (mm2(xor_ex(layers[0][i], layers[1][i])) > 0.1)
            ++ cut_layers;
        if (print_z[i] < 12.5)
            // The hole and the bridge over it (Z 11.7).
            continue;
        if (! expolygons_contain(layers[0][i], middle)) {
            // The model has the gap over the counterbore from the face to its far end: nothing to bridge, the cut grows by the
            // slope only (1.5 x 0.14 mm at most, see apply_overhangs_cut()). Before: 1.4 mm2 more (two triangles) in the
            // last of these layers.
            ++ gap_layers;
            INFO("layer " << i << " Z " << print_z[i]);
            CHECK(mm2(diff_ex(layers[1][i], offset_ex(layers[1][i - 1], float(scale_(1.5 * 0.14 + 0.02))))) < 0.05);
        } else if (closing == 0)
            closing = i;
    }
    CHECK(cut_layers > 5);
    CHECK(gap_layers > 3);
    // Then one bridge over the counterbore.
    REQUIRE(closing > 0);
    CHECK(expolygons_contain(layers[1][closing], middle));
    // [OverhangsCutClosing]: the whole of it, in the layer the model closes, and from there on the model as sliced. Before
    // 2026-12-28 a strip was left along the far end and one along the flared mouth; the cut followed the mouth's slope for 8
    // more layers.
    for (size_t i = closing; i < layers[0].size(); ++ i) {
        INFO("layer " << i << " Z " << print_z[i]);
        CHECK(mm2(diff_ex(layers[0][i], layers[1][i])) < 0.05);
    }
}

namespace {

// A block with a round (or square, 4 sides) hole from its -X face: `tilt` degrees up from horizontal (90: from below), `depth` deep
// (0: through), with a drill point of 118 degrees or a flat end. The hole starts at Z `z`.
TriangleMesh block_with_hole(const Vec3d &size, double diameter, double tilt, double depth, bool drill_point, double z, int sides = 64)
{
    TriangleMesh block(its_make_cube(size.x(), size.y(), size.z()));
    const double angle  = tilt * PI / 180.;
    const double before = 0.5 * diameter + 1.;
    const double length = depth > 0 ? depth : 2. * size.x();
    const double radius = 0.5 * diameter / (sides == 4 ? std::cos(PI / 4.) : 1.);
    // (A bit more than a full turn divided by the sides would repeat the first point.)
    const double step   = 2. * PI / (sides - 0.1);
    const Vec3d  dir(std::cos(angle), 0., std::sin(angle));
    const Vec3d  mouth = tilt == 90. ? Vec3d(0.5 * size.x(), 0.5 * size.y(), 0.) : Vec3d(0., 0.5 * size.y(), z);
    const auto place = [&](TriangleMesh mesh, double along) {
        if (sides == 4)
            mesh.rotate_z(float(PI / 4.));
        mesh.transform(Geometry::assemble_transform(mouth + along * dir, Vec3d(0., 0.5 * PI - angle, 0.)));
        return mesh;
    };
    if (drill_point)
        // Its base a bit inside the straight part.
        MeshBoolean::cgal::minus(block, place(TriangleMesh(its_make_cone(radius, radius / std::tan(59. * PI / 180.), step)), length - 0.001));
    MeshBoolean::cgal::minus(block, place(TriangleMesh(its_make_cylinder(radius, length + before, step)), - before));
    return block;
}

using LayerOutlines = std::vector<std::pair<double, ExPolygons>>;

LayerOutlines slice_outlines(const TriangleMesh &mesh, std::initializer_list<Slic3r::ConfigBase::SetDeserializeItem> items, const char *slope)
{
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({ { "layer_height", "0.2" }, { "first_layer_height", "0.24" }, { "nozzle_diameter", "0.4" },
                                    { "perimeters", "1" }, { "fill_density", "0" } });
    config.set_deserialize_strict(items);
    config.set_deserialize_strict({ { "overhangs_max_slope", slope } });
    Print print;
    Model model;
    Test::init_print({ mesh }, print, model, config);
    print.process();
    LayerOutlines out;
    for (const Layer *layer : print.objects().front()->layers())
        out.emplace_back(layer->print_z, layer->lslices);
    return out;
}

double square_mm(const ExPolygons &polygons) { return Slic3r::area(polygons) / (scale_(1.) * scale_(1.)); }

// What the cut took away, without slivers of rounding.
ExPolygons cut_away(const ExPolygons &model, const ExPolygons &cut) { return opening_ex(diff_ex(model, cut), float(scale_(0.03))); }

void check_not_cut(const TriangleMesh &mesh, std::initializer_list<Slic3r::ConfigBase::SetDeserializeItem> items, const char *slope)
{
    const LayerOutlines model = slice_outlines(mesh, items, "0"), cut = slice_outlines(mesh, items, slope);
    REQUIRE(model.size() == cut.size());
    // The model has overhangs past the slope.
    double overhang = 0;
    for (size_t i = 1; i < model.size(); ++ i)
        overhang = std::max(overhang, square_mm(diff_ex(model[i].second, offset_ex(model[i - 1].second, float(scale_(0.05))))));
    CHECK(overhang > 0.1);
    for (size_t i = 0; i < model.size(); ++ i) {
        INFO("z " << model[i].first);
        CHECK(square_mm(cut_away(model[i].second, cut[i].second)) < 0.05);
    }
}

} // namespace

TEST_CASE("Overhangs cut: a hole of a few microns left by the hole size compensation", "[OverhangsCut][OverhangsCutTinyHole]") {
    // Sweep of 2026-12-28: a square duct at 75 degrees with a drill point crashed the slicer, the last bit of the point was a hole of 1.3
    // microns that vanished when it was grown. It is a slanted hole: as sliced.
    const TriangleMesh mesh = block_with_hole({ 40., 20., 60. }, 10., 75., 20., true, 20., 4);
    for (const char *layer_height : { "0.3", "0.2" }) {
        INFO("layer height " << layer_height);
        check_not_cut(mesh, { { "layer_height", layer_height }, { "hole_size_compensation", "0.1" } }, "35%");
    }
}

TEST_CASE("Overhangs cut: slanted holes are left as sliced with a small slope too", "[OverhangsCut][OverhangsCutSlanted]") {
    // Sweep of 2026-12-28: with 15 % the sides of a slanted hole count as fronts as well, most of them face across it, and it was taken
    // for a horizontal hole.
    SECTION("2 mm, 20 degrees, blind") { check_not_cut(block_with_hole({ 16., 12., 14. }, 2., 20., 4., true, 4.), {}, "15%"); }
    SECTION("3 mm, 20 degrees, through") { check_not_cut(block_with_hole({ 16., 12., 16. }, 3., 20., 0., false, 4.), {}, "15%"); }
    SECTION("6 mm, 45 degrees, blind") { check_not_cut(block_with_hole({ 20., 16., 20. }, 6., 45., 3., false, 8.), {}, "15%"); }
    SECTION("10 mm, 20 degrees, blind") { check_not_cut(block_with_hole({ 20., 20., 24. }, 10., 20., 5., false, 8.), {}, "15%"); }
}

TEST_CASE("Overhangs cut: drill points and countersinks from below are cones, not domes", "[OverhangsCut][OverhangsCutCones]") {
    // Sweep of 2026-12-28.
    SECTION("drill point, thick layers, with the bridge layers of floating holes") {
        // A step of the cone was taken for a floating hole, which got bridge layers, and those made the cone a dome.
        for (const double diameter : { 3., 25. }) {
            INFO("diameter " << diameter);
            const TriangleMesh mesh = block_with_hole({ diameter + 10., diameter + 10., 0.8 * diameter + 4. }, diameter, 90., 0.5 * diameter, true, 0.);
            check_not_cut(mesh, { { "layer_height", "0.3" }, { "floating_hole_bridges", "1" } }, "35%");
            // No bridge layers in it either: every layer of the cone as with the option off.
            const LayerOutlines off = slice_outlines(mesh, { { "layer_height", "0.3" } }, "0");
            const LayerOutlines on  = slice_outlines(mesh, { { "layer_height", "0.3" }, { "floating_hole_bridges", "1" } }, "0");
            REQUIRE(off.size() == on.size());
            for (size_t i = 0; i < off.size(); ++ i)
                CHECK(square_mm(xor_ex(off[i].second, on[i].second)) < 0.01);
        }
    }
    SECTION("countersink, thin layers, hole size compensation") {
        // One uneven step among equal ones made a dome.
        for (const double top : { 2., 1.155 }) {
            INFO("cone 2 mm wide, " << top << " mm high");
            TriangleMesh block(its_make_cube(16., 16., 8.));
            const auto cone = [](double radius, double height) {
                TriangleMesh mesh(its_make_cone(radius, height, 2. * PI / 63.9));
                mesh.translate(8.f, 8.f, 0.f);
                return mesh;
            };
            // From radius 4 at the bottom to the 4 mm hole.
            MeshBoolean::cgal::minus(block, cone(4., 2. * top));
            TriangleMesh hole(its_make_cylinder(2., 10., 2. * PI / 63.9));
            hole.translate(8.f, 8.f, -1.f);
            MeshBoolean::cgal::minus(block, hole);
            check_not_cut(block, { { "layer_height", "0.1" }, { "hole_size_compensation", "0.1" } }, "35%");
        }
    }
}

TEST_CASE("Overhangs cut: a hole rising by 3 or 5 degrees closes where the model does", "[OverhangsCut][OverhangsCutTilted]") {
    // Sweep of 2026-12-28: the model closes over such a hole a bit further along in every layer. The bridges over the closed part were
    // diagonal, with a triangular pocket left open behind them (3 mm), or missing until the whole hole had closed (16 mm, blind).
    const auto check = [](const TriangleMesh &mesh) {
        const LayerOutlines model = slice_outlines(mesh, {}, "0"), cut = slice_outlines(mesh, {}, "0.1");
        REQUIRE(model.size() == cut.size());
        const BoundingBox box = get_extents(model.front().second);
        size_t cut_layers = 0;
        for (size_t i = 0; i < model.size(); ++ i) {
            INFO("z " << model[i].first);
            const ExPolygons away = cut_away(model[i].second, cut[i].second);
            cut_layers += ! away.empty();
            // The opening of the model (in its outline or enclosed) along the hole, X: nothing is open more than two lines away from it,
            // but for the drill point behind it.
            const ExPolygons open = opening_ex(diff_ex({ ExPolygon(box.polygon()) }, model[i].second), float(scale_(0.03)));
            const BoundingBox opening = get_extents(open);
            // Not lopsided: the hole is in the middle of the block, as much is cut on both of its sides.
            const Polygons half = { BoundingBox(box.min, Point(box.max.x(), box.center().y())).polygon() };
            CHECK(std::abs(square_mm(intersection_ex(away, half)) - square_mm(diff_ex(away, half))) < 0.3 + 0.05 * square_mm(away));
            for (const ExPolygon &piece : away) {
                const BoundingBox b = get_extents(piece);
                CHECK(! open.empty());
                if (! open.empty()) {
                    CHECK(b.min.x() > opening.min.x() - scale_(1.));
                    CHECK(b.max.x() < opening.max.x() + scale_(4.));
                }
            }
        }
        CHECK(cut_layers > 3);
    };
    SECTION("3 mm, 3 degrees, through") { check(block_with_hole({ 20., 11., 12. }, 3., 3., 0., false, 4.)); }
    SECTION("2 mm, 5 degrees, through") { check(block_with_hole({ 14., 10., 10. }, 2., 5., 0., false, 4.)); }
    SECTION("16 mm, 5 degrees, blind with a drill point") { check(block_with_hole({ 45., 28., 28. }, 16., 5., 32., true, 10.)); }
}

TEST_CASE("Overhangs cut: the end of a slanted hole is as sliced", "[OverhangsCut][OverhangsCutSlantedEnd]") {
    // Sweep of 2026-12-29 over 2055 shapes: the roof of a steep hole and its flat end close like a gable, with a level ridge from wall to
    // wall, and the drill point of one closes from all sides like a dome.
    SECTION("10 mm, 60 degrees, flat end") { check_not_cut(block_with_hole({ 30., 16., 36. }, 10., 60., 20., false, 8.), {}, "35%"); }
    SECTION("10 mm square, 20 degrees, pointed end") { check_not_cut(block_with_hole({ 16., 16., 22. }, 10., 20., 5., true, 9., 4), {}, "35%"); }
    SECTION("6 mm, 45 degrees, drill point") { check_not_cut(block_with_hole({ 20., 12., 26. }, 6., 45., 12., true, 7.), {}, "35%"); }
    SECTION("6 mm, 60 degrees, drill point at the face") { check_not_cut(block_with_hole({ 14., 12., 32. }, 6., 60., 3., true, 7.), {}, "35%"); }
    SECTION("16 mm, 60 degrees, drill point") { check_not_cut(block_with_hole({ 36., 22., 60. }, 16., 60., 32., true, 18.), {}, "35%"); }
}

TEST_CASE("Overhangs cut: horizontal holes are cut whatever their size, direction and ends", "[OverhangsCut][OverhangsCutLevel]") {
    // Sum over the layers of what was cut, mm2.
    const auto cut_of = [](const TriangleMesh &mesh, std::initializer_list<Slic3r::ConfigBase::SetDeserializeItem> items, const char *slope) {
        const LayerOutlines model = slice_outlines(mesh, items, "0"), cut = slice_outlines(mesh, items, slope);
        REQUIRE(model.size() == cut.size());
        double sum = 0;
        for (size_t i = 0; i < model.size(); ++ i)
            sum += square_mm(cut_away(model[i].second, cut[i].second));
        return sum;
    };
    SECTION("2 mm, closing in one layer") {
        // With 2.9.8.08 not cut in 3 of 4 directions: the ceiling rose on one side only.
        for (const float angle : { 0.f, 30.f, 45.f, 90.f }) {
            INFO("turned by " << angle << " degrees");
            TriangleMesh mesh = block_with_hole({ 16., 8., 5. }, 2., 0., 0., false, 2.);
            mesh.rotate_z(float(angle * PI / 180.));
            CHECK(cut_of(mesh, {}, "50%") > 1.);
        }
    }
    // A cylinder along X in the middle of a block, from x0 to x1.
    const auto drill = [](TriangleMesh &block, double radius, double x0, double x1, double y, double z) {
        TriangleMesh hole(its_make_cylinder(radius, x1 - x0, 2. * PI / 63.9));
        hole.transform(Geometry::assemble_transform(Vec3d(x0, y, z), Vec3d(0., 0.5 * PI, 0.)));
        MeshBoolean::cgal::minus(block, hole);
    };
    SECTION("closed at both ends") {
        TriangleMesh block(its_make_cube(30., 14., 14.));
        drill(block, 4., 5., 25., 7., 7.);
        CHECK(cut_of(block, {}, "35%") > 20.);
    }
    SECTION("counterbore") {
        // The step to the smaller hole is neither a slope nor a hole that narrows, wherever it is.
        for (const double depth : { 4., 6.5, 8., 9.5 }) {
            TriangleMesh block(its_make_cube(16., 16., 16.));
            drill(block, 5., -1., depth, 8., 8.);
            drill(block, 2.7, depth - 1., 17., 8., 8.);
            for (const char *slope : { "15%", "35%" }) {
                INFO("depth " << depth << ", slope " << slope);
                CHECK(cut_of(block, {}, slope) > 10.);
            }
        }
    }
}
