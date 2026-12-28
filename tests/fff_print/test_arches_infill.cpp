#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>

#include <boost/algorithm/string/predicate.hpp>

#include <algorithm>
#include <cmath>
#include <map>
#include <string>
#include <vector>

#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/Fill/FillArches.hpp"
#include "libslic3r/GCodeReader.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/Surface.hpp"
#include "libslic3r/TriangleMesh.hpp"

#include "test_data.hpp"

using namespace Slic3r;
using namespace Slic3r::Test;

namespace {

Polygons square(double x0, double y0, double x1, double y1)
{
    return { Polygon{ Point::new_scale(x0, y0), Point::new_scale(x1, y0), Point::new_scale(x1, y1), Point::new_scale(x0, y1) } };
}

// n layers of 0.2 mm with the same area, the load on the uppermost one.
std::vector<ArchesLayer> layers(size_t n, const Polygons &area, const Polygons &load)
{
    std::vector<ArchesLayer> out(n);
    for (ArchesLayer &layer : out) {
        layer.area = layer.free = area;
        layer.height = 0.2;
    }
    out.back().load = load;
    return out;
}

double total(const Polylines &lines)
{
    double out = 0.;
    for (const Polyline &pl : lines)
        out += unscaled(pl.length());
    return out;
}

std::vector<Polylines> arches(const std::vector<ArchesLayer> &layers, double angle = 0.)
{
    return arches_infill(layers, angle, scaled<double>(5.), scaled<double>(1.));
}

// Every point of a line lies on a line of the layer below within the height of the layer, or next to the end of the area.
bool supported(const std::vector<ArchesLayer> &layers, const std::vector<Polylines> &lines, double min_length)
{
    for (size_t i = 1; i < lines.size(); ++ i) {
        // Longer by the height of the layer (45 degrees), offset() doesn't extend the ends.
        Polylines longer = lines[i - 1];
        for (Polyline &pl : longer)
            pl.extend_start(scaled<double>(layers[i].height + 0.01)), pl.extend_end(scaled<double>(layers[i].height + 0.01));
        const Polygons below = offset(longer, scaled<float>(0.05));
        const Polygons walls = diff(offset(layers[i].area, scaled<float>(1.)), shrink(layers[i - 1].area, scaled<float>(min_length + layers[i].height)));
        for (const Polyline &pl : diff_pl(lines[i], union_(below, walls)))
            // The last gap in the middle of an arch is closed in one go.
            if (pl.length() > scaled<double>(0.55 * min_length)) {
                UNSCOPED_INFO("layer " << i << " " << unscaled(pl.points.front()).transpose() << " to " << unscaled(pl.points.back()).transpose());
                return false;
            }
    }
    return true;
}

Polylines sparse_infill(const PrintObject &object, double z)
{
    Polylines out;
    for (const Layer *layer : object.layers())
        if (std::abs(layer->print_z - z) < 0.01)
            for (const LayerRegion *layerm : layer->regions())
                for (const ExtrusionEntity *entity : layerm->fills().flatten().entities)
                    if (entity->role() == ExtrusionRole::InternalInfill)
                        entity->collect_polylines(out);
    return out;
}

} // namespace

TEST_CASE("Arches infill: the lines open in the middle and end at the walls", "[ArchesInfill]") {
    // 40 mm between the walls, lines along x.
    const std::vector<ArchesLayer> in  = layers(150, square(-20, -12, 20, 12), square(-20, -12, 20, 12));
    const std::vector<Polylines>   out = arches(in);
    // Lines at -10, -5, 0, 5, 10.
    REQUIRE(out.back().size() == 5);
    CHECK(total(out.back()) == Catch::Approx(5 * 40.).epsilon(0.001));
    // 10 mm below, half of every line is left, in two pieces of 10 mm at the walls.
    const Polylines &half = out[149 - 50];
    REQUIRE(half.size() == 10);
    for (const Polyline &pl : half) {
        CHECK(unscaled(pl.length()) == Catch::Approx(10.).margin(0.01));
        CHECK(std::max(std::abs(unscaled(pl.points.front().x())), std::abs(unscaled(pl.points.back().x()))) == Catch::Approx(20.).margin(0.01));
    }
    // Nothing deeper than half of the width.
    CHECK(out[149 - 101].empty());
    CHECK(out.front().empty());
    CHECK(supported(in, out, 1.));
    // The lines stay at the same place in all layers.
    for (const Polylines &lines : out)
        for (const Polyline &pl : lines)
            CHECK(std::abs(std::remainder(unscaled(pl.points.front().y()), 5.)) < 0.001);
}

TEST_CASE("Arches infill: a top in the middle leans to the closer wall, down to the floor when it is close", "[ArchesInfill]") {
    std::vector<ArchesLayer> in = layers(150, square(-20, -12, 20, 12), square(4, -12, 10, 12));
    std::vector<Polylines>   out = arches(in);
    CHECK(supported(in, out, 1.));
    for (const Polylines &lines : out)
        for (const Polyline &pl : lines)
            CHECK(std::min(pl.points.front().x(), pl.points.back().x()) >= scaled<coord_t>(3.99));
    CHECK(out[149 - 85].empty());
    // Only 4 mm down to the floor: still carried by the lowest layer.
    in  = layers(20, square(-20, -12, 20, 12), square(-20, -12, 20, 12));
    out = arches(in);
    CHECK(total(out.front()) == Catch::Approx(5 * 2 * (20. - 19 * 0.2)).epsilon(0.001));
    CHECK(supported(in, out, 1.));
}

TEST_CASE("Arches infill: walls that change with the height, turned lines", "[ArchesInfill]") {
    // A wall in the middle that ends 6 mm below the top, and a slanted outer wall.
    std::vector<ArchesLayer> in(150);
    for (size_t i = 0; i < in.size(); ++ i) {
        in[i].height = 0.2;
        in[i].area   = square(-20. - 0.05 * double(150 - i), -12, 20, 12);
        if (i < 120)
            in[i].area = diff(in[i].area, square(5, -8, 7, 30));
        in[i].free = in[i].area;
    }
    in.back().load = in.back().area;
    for (double angle : { 0., 0.7, M_PI / 2., 2.5 }) {
        INFO("angle " << angle);
        const std::vector<Polylines> out = arches(in, angle);
        CHECK(! out.back().empty());
        CHECK(supported(in, out, 1.));
        for (size_t i = 0; i < out.size(); ++ i)
            CHECK(total(diff_pl(out[i], offset(in[i].area, scaled<float>(0.01)))) == 0.);
    }
}

TEST_CASE("Arches infill: a sliced block", "[ArchesInfill]") {
    for (const char *gradual : { "0", "1" })
        for (const char *combine : { "1", "2" }) {
            INFO("gradual " << gradual << " combined " << combine);
            DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
            config.set_deserialize_strict({ { "layer_height", "0.2" }, { "first_layer_height", "0.2" }, { "fill_density", "5%" }, { "fill_pattern", "arches" },
                { "infill_extrusion_width", "0.4" }, { "skirts", "0" }, { "top_solid_layers", "4" }, { "bottom_solid_layers", "4" },
                { "gradual_infill", gradual }, { "infill_every_layers", combine } });
            Print print;
            Model model;
            init_print({ make_cube(30., 30., 60.) }, print, model, config);
            print.process();
            const PrintObject &object = *print.objects().front();
            // Below the top as dense as a normal infill or denser, nothing halfway up.
            const Polylines top = sparse_infill(object, 59.2), middle = sparse_infill(object, 30.);
            // One of the two layers with combined layers.
            CHECK(total(top) + total(sparse_infill(object, 59.)) > 60.);
            CHECK(middle.empty());
            // The top layers are complete.
            CHECK(std::none_of(object.layers().back()->regions().begin(), object.layers().back()->regions().end(),
                [](const LayerRegion *layerm) { return layerm->fills().empty(); }));
        }
}

TEST_CASE("Arches infill: the lines reach the walls and are joined along them", "[ArchesInfill][ArchesAnchors]") {
    // The lines were clipped to the infill area shrunk a second time by half a line width (Fill::fill_surface() had done it once):
    // their ends stopped short of the walls (less overlap with the perimeters), connect_infill() found none of them on the edge
    // and every piece was printed on its own, a travel and a retraction each (2026-12-27). Now as the other patterns: ends on
    // the edge, joined along it. Two halves of arches in a 20 x 20 mm area, from the wall at X 0 to the middle, 5 mm apart.
    FillArches fill;
    fill.spacing = 0.4;
    fill.overlap = 0.;
    fill.lines   = { Polyline{ Point::new_scale(0., 5.), Point::new_scale(10., 5.) }, Polyline{ Point::new_scale(0., 10.), Point::new_scale(10., 10.) } };
    Surface surface(stInternal, ExPolygon(square(0., 0., 20., 20.).front()));
    FillParams params;
    params.density           = 0.05f;
    params.anchor_length     = 2.4f;
    params.anchor_length_max = 12.f;
    params.dont_adjust       = true;
    const Polylines out = fill.fill_surface(&surface, params);
    REQUIRE(out.size() == 1);
    // From the middle to the wall (inside it by half a line width), along it, back to the middle.
    CHECK(total(out) == Catch::Approx(2. * 9.8 + 5.).margin(0.01));
    CHECK(unscaled(get_extents(out).min.x()) == Catch::Approx(0.2).margin(0.001));
    // Without anchors (infill_anchor_max 0): the halves on their own, still up to the edge.
    params.anchor_length = params.anchor_length_max = 0.f;
    const Polylines apart = fill.fill_surface(&surface, params);
    CHECK(apart.size() == 2);
    CHECK(total(apart) == Catch::Approx(2. * 9.8).margin(0.01));
}
