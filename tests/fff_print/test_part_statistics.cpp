// Fork: time and filament of each part on the plate (PrintStatistics::parts), counted between the object labels of the G-code.
#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include <catch2/generators/catch_generators.hpp>

#include <map>
#include <sstream>

#include <boost/algorithm/string/predicate.hpp>

#include "libslic3r/GCodeReader.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/PrintConfig.hpp"

#include "test_data.hpp"

using namespace Slic3r;
using namespace Slic3r::Test;
using Catch::Approx;

namespace {

DynamicPrintConfig plate_config(std::initializer_list<ConfigBase::SetDeserializeItem> items = {})
{
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({
        { "layer_height", 0.2 }, { "first_layer_height", 0.2 }, { "nozzle_diameter", "0.4" }, { "filament_diameter", "1.75" },
        { "use_relative_e_distances", 1 }, { "layer_gcode", "G92 E0" }, { "filament_density", "1.24" }, { "filament_cost", "25" },
        { "gcode_flavor", "klipper" }, { "gcode_label_objects", "firmware" }, { "start_gcode", "" }, { "end_gcode", "" },
        { "cooling", "0" }, { "skirts", 1 }, { "brim_width", 3 }
    });
    config.set_deserialize_strict(items);
    return config;
}

ModelObject* add_box(Model &model, const std::string &name, double size, const std::vector<Vec2d> &positions)
{
    ModelObject *object = model.add_object();
    object->name = name;
    object->add_volume(TriangleMesh(its_make_cube(size, size, 5.)));
    for (const Vec2d &p : positions)
        object->add_instance()->set_offset(Vec3d(p.x(), p.y(), 0.));
    object->ensure_on_bed();
    return object;
}

// Two copies of a large box and a small one.
void add_plate(Model &model)
{
    add_box(model, "large", 20., { { 40., 40. }, { 80., 40. } });
    add_box(model, "small", 8., { { 60., 90. } });
}

struct Sum { double time = 0., silent = 0., filament = 0., weight = 0., cost = 0.; };

Sum sum_of_all(const PrintStatistics &stats)
{
    Sum sum;
    auto add = [&sum](const PrintStatistics::Part &p) {
        sum.time += p.normal_print_time; sum.silent += p.silent_print_time; sum.filament += p.used_filament; sum.weight += p.weight; sum.cost += p.cost;
    };
    add(stats.no_part);
    for (const PrintStatistics::Part &p : stats.parts)
        add(p);
    return sum;
}

void check_sums(const PrintStatistics &stats)
{
    const Sum sum = sum_of_all(stats);
    CHECK(sum.time     == Approx(stats.normal_print_time_seconds).epsilon(1e-5));
    CHECK(sum.filament == Approx(stats.total_used_filament).epsilon(1e-9));
    CHECK(sum.weight   == Approx(stats.total_weight).epsilon(1e-9));
    CHECK(sum.cost     == Approx(stats.total_cost).epsilon(1e-9));
}

// Filament between the labels, read from the G-code itself. What was pulled back and is pushed out again is not used twice.
std::map<std::string, double> filament_between_labels(const std::string &gcode)
{
    std::map<std::string, double> out;
    std::string                   part;
    double                        retracted = 0.;
    std::istringstream            in(gcode);
    for (std::string line; std::getline(in, line);) {
        if (boost::starts_with(line, "EXCLUDE_OBJECT_START NAME="))
            part = line.substr(26);
        else if (boost::starts_with(line, "EXCLUDE_OBJECT_END"))
            part.clear();
        else if (boost::starts_with(line, "G1 "))
            if (const size_t e = line.find(" E"); e != std::string::npos) {
                retracted -= std::atof(line.c_str() + e + 2);
                if (retracted < 0.) {
                    out[part] -= retracted;
                    retracted = 0.;
                }
            }
    }
    return out;
}

} // namespace

TEST_CASE("Time and filament per part: together they are the total, with every kind of label", "[PartStatistics]") {
    const auto [flavor, labels] = GENERATE(table<std::string, std::string>({
        { "klipper", "firmware" }, { "klipper", "octoprint" }, { "marlin2", "firmware" }, { "marlin", "octoprint" }, { "reprapfirmware", "firmware" } }));
    INFO(flavor << " " << labels);
    Model model;
    add_plate(model);
    Print print;
    print.apply(model, plate_config({ { "gcode_flavor", flavor }, { "gcode_label_objects", labels }, { "silent_mode", 1 } }));
    REQUIRE(! gcode(print).empty());

    const PrintStatistics &stats = print.print_statistics();
    REQUIRE(stats.parts.size() == 3);
    CHECK(stats.parts[0].name == "large");
    CHECK(stats.parts[1].name == "large");
    CHECK(stats.parts[2].name == "small");
    CHECK(stats.parts[0].object_id == model.objects[0]->id());
    CHECK(stats.parts[1].object_id == model.objects[0]->id());
    CHECK(stats.parts[2].object_id == model.objects[1]->id());

    check_sums(stats);
    if (boost::starts_with(flavor, "marlin"))
        CHECK(sum_of_all(stats).silent == Approx(stats.silent_print_time_seconds).epsilon(1e-5));

    // The copies are the same, the small box takes less of both: 20 x 20 to 8 x 8 mm, but slower because of its small perimeters.
    CHECK(stats.parts[0].weight == Approx(stats.parts[1].weight).epsilon(0.02));
    CHECK(stats.parts[0].normal_print_time == Approx(stats.parts[1].normal_print_time).epsilon(0.05));
    CHECK(stats.parts[0].weight > 3. * stats.parts[2].weight);
    CHECK(stats.parts[0].normal_print_time > 1.5 * stats.parts[2].normal_print_time);
    CHECK(stats.parts[2].normal_print_time > 0.);
    // Skirt and brim belong to no part.
    CHECK(stats.no_part.weight > 0.);
    CHECK(stats.no_part.normal_print_time > 0.);
}

TEST_CASE("Filament per part is what the G-code extrudes between the labels", "[PartStatistics]") {
    Model model;
    add_plate(model);
    Print print;
    print.apply(model, plate_config());
    const std::string              code  = gcode(print);
    const PrintStatistics         &stats = print.print_statistics();
    const std::map<std::string, double> read = filament_between_labels(code);
    REQUIRE(stats.parts.size() == 3);
    REQUIRE(read.size() == 4);
    CHECK(stats.parts[0].used_filament == Approx(read.at("'large_(Instance_1)'")).margin(0.01));
    CHECK(stats.parts[1].used_filament == Approx(read.at("'large_(Instance_2)'")).margin(0.01));
    CHECK(stats.parts[2].used_filament == Approx(read.at("'small'")).margin(0.01));
    CHECK(stats.no_part.used_filament  == Approx(read.at("")).margin(0.01));
    // Without skirt and brim nothing is left over but a retraction.
    print.apply(model, plate_config({ { "skirts", 0 }, { "brim_type", "no_brim" }, { "brim_width", 0 } }));
    REQUIRE(! gcode(print).empty());
    REQUIRE(stats.parts.size() == 3);
    check_sums(stats);
    CHECK(stats.no_part.weight < 0.02 * stats.parts[2].weight);
}

TEST_CASE("Time per part is about the time of the part alone", "[PartStatistics]") {
    // One after the other, so that the parts can be compared with prints of only one of them.
    const DynamicPrintConfig config = plate_config({ { "skirts", 0 }, { "brim_type", "no_brim" }, { "brim_width", 0 }, { "complete_objects", 1 },
        { "extruder_clearance_radius", 5 }, { "extruder_clearance_height", 50 } });
    auto alone = [&config](const std::string &name, double size) {
        Model model;
        add_box(model, name, size, { { 60., 60. } });
        Print print;
        print.apply(model, config);
        REQUIRE(! gcode(print).empty());
        return double(print.print_statistics().normal_print_time_seconds);
    };
    Model model;
    add_plate(model);
    Print print;
    print.apply(model, config);
    REQUIRE(! gcode(print).empty());
    const PrintStatistics &stats = print.print_statistics();
    REQUIRE(stats.parts.size() == 3);
    check_sums(stats);
    const double large = alone("large", 20.), small = alone("small", 8.);
    CHECK(stats.parts[0].normal_print_time == Approx(large).epsilon(0.03));
    CHECK(stats.parts[1].normal_print_time == Approx(large).epsilon(0.03));
    CHECK(stats.parts[2].normal_print_time == Approx(small).epsilon(0.03));
}

TEST_CASE("Time and filament per part with a wipe tower", "[PartStatistics]") {
    Model model;
    add_plate(model);
    model.objects[1]->config.set_key_value("extruder", new ConfigOptionInt(2));
    Print print;
    print.apply(model, plate_config({
        { "nozzle_diameter", "0.4,0.4" }, { "filament_diameter", "1.75,1.75" }, { "filament_density", "1.24,1.04" }, { "filament_cost", "25,40" },
        { "single_extruder_multi_material", 1 }, { "wipe_tower", 1 }, { "wipe_tower_x", 120 }, { "wipe_tower_y", 40 }, { "skirts", 0 },
        { "gcode_flavor", "marlin2" }, { "filament_type", "PLA;PLA" }, { "temperature", "210,210" }, { "first_layer_temperature", "210,210" } }));
    REQUIRE(print.validate().empty());
    REQUIRE(! gcode(print).empty());
    const PrintStatistics &stats = print.print_statistics();
    REQUIRE(stats.total_toolchanges > 10);
    REQUIRE(stats.parts.size() == 3);
    check_sums(stats);
    // The tower is not part of a part.
    CHECK(stats.total_wipe_tower_filament_weight > 0.);
    CHECK(stats.no_part.weight > 0.9 * stats.total_wipe_tower_filament_weight);
    CHECK(stats.parts[0].weight == Approx(stats.parts[1].weight).epsilon(0.05));
}

TEST_CASE("No time and filament per part without object labels", "[PartStatistics]") {
    // Switched off, or the firmware has none.
    const auto [flavor, labels] = GENERATE(table<std::string, std::string>({ { "klipper", "disabled" }, { "marlin2", "disabled" }, { "smoothie", "firmware" } }));
    INFO(flavor << " " << labels);
    Model model;
    add_plate(model);
    Print print;
    print.apply(model, plate_config({ { "gcode_flavor", flavor }, { "gcode_label_objects", labels } }));
    REQUIRE(! gcode(print).empty());
    CHECK(print.print_statistics().parts.empty());
    CHECK(print.print_statistics().no_part.weight == 0.);
    CHECK(print.print_statistics().total_weight > 0.);
    // Switched on afterwards, and off again: nothing is left of the last slice.
    print.apply(model, plate_config());
    REQUIRE(! gcode(print).empty());
    CHECK(print.print_statistics().parts.size() == 3);
    print.apply(model, plate_config({ { "gcode_label_objects", "disabled" } }));
    REQUIRE(! gcode(print).empty());
    CHECK(print.print_statistics().parts.empty());
}
