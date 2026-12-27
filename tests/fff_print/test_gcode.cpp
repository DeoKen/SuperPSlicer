/**
 * Mostly ported from t/gcode.t
 */

#include <sstream>
#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>

#include <memory>
#include <regex>
#include <fstream>

#include <boost/nowide/cstdio.hpp>
#include <boost/nowide/fstream.hpp>

#include "libslic3r/ForkVersion.hpp"
#include "libslic3r/GCode.hpp"
#include "libslic3r/Semver.hpp"
#include "libslic3r/TriangleSelector.hpp"
#include "libslic3r/Geometry/ConvexHull.hpp"
#include "test_data.hpp"

using namespace Slic3r;
using namespace Test;
using namespace Catch;

constexpr bool debug_files = false;

SCENARIO("Origin manipulation", "[GCode]") {
	Slic3r::GCodeGenerator gcodegen;
	WHEN("set_origin to (10,0)") {
    	gcodegen.set_origin(Vec2d(10,0));
    	REQUIRE(gcodegen.origin() == Vec2d(10, 0));
    }
	WHEN("set_origin to (10,0) and translate by (5, 5)") {
		gcodegen.set_origin(Vec2d(10,0));
		gcodegen.set_origin(gcodegen.origin() + Vec2d(5, 5));
		THEN("origin returns reference to point") {
    		REQUIRE(gcodegen.origin() == Vec2d(15,5));
    	}
    }
}


TEST_CASE("Wiping speeds", "[GCode]") {
    DynamicPrintConfig config = Slic3r::DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({
	    { "wipe", "1" },
        { "retract_layer_change", "0" },
    });
    bool have_wipe = false;
    std::vector<double> retract_speeds;
    bool extruded_on_this_layer = false;
    bool wiping_on_new_layer = false;

	GCodeReader parser;
    std::string gcode = Slic3r::Test::slice({TestMesh::cube_20x20x20}, config);
    parser.parse_buffer(gcode, [&] (Slic3r::GCodeReader &self, const Slic3r::GCodeReader::GCodeLine &line) {
        if (line.travel() && line.dist_Z(self) != 0) {
            extruded_on_this_layer = false;
        } else if (line.extruding(self) && line.dist_XY(self) > 0) {
            extruded_on_this_layer = true;
        } else if (line.retracting(self) && line.dist_XY(self) > 0) {
            have_wipe = true;
            wiping_on_new_layer = !extruded_on_this_layer;
            const double f = line.has_f() ? line.f() : self.f();
            double move_time = line.dist_XY(self) / f;
            retract_speeds.emplace_back(std::abs(line.dist_E(self)) / move_time);
        }
    });
    CHECK(have_wipe);
    double expected_retract_speed = config.option<ConfigOptionFloats>("retract_speed")->get_at(0) * 60;
    for (const double retract_speed : retract_speeds) {
        INFO("Wipe moves don\'t retract faster than configured speed");
        CHECK(retract_speed < expected_retract_speed);
    }
    INFO("No wiping after layer change");
    CHECK(!wiping_on_new_layer);
}

bool has_moves_below_z_offset(const DynamicPrintConfig& config) {
	GCodeReader parser;
    std::string gcode = Slic3r::Test::slice({TestMesh::cube_20x20x20}, config);

    unsigned moves_below_z_offset{};
    double configured_offset = config.opt_float("z_offset");
    parser.parse_buffer(gcode, [&] (Slic3r::GCodeReader &self, const Slic3r::GCodeReader::GCodeLine &line) {
        if (line.travel() && line.has_z() && line.z() < configured_offset) {
            moves_below_z_offset++;
        }
    });
    return moves_below_z_offset > 0;
}

TEST_CASE("Z moves with offset", "[GCode]") {
    DynamicPrintConfig config = Slic3r::DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({
	    { "z_offset", 5 },
        { "start_gcode", "" },
    });

    INFO("No lift");
    CHECK(!has_moves_below_z_offset(config));

    config.set_deserialize_strict({{ "retract_lift", "3" }});
    INFO("Lift < z offset");
    CHECK(!has_moves_below_z_offset(config));

    config.set_deserialize_strict({{ "retract_lift", "6" }});
    INFO("Lift > z offset");
    CHECK(!has_moves_below_z_offset(config));
}

std::optional<double> parse_axis(const std::string& line, const std::string& axis) {
    std::smatch matches;
    if (std::regex_search(line, matches, std::regex{axis + "(\\d+)"})) {
        std::string matchedValue = matches[1].str();
        return std::stod(matchedValue);
    }
    return std::nullopt;
}

/**
* This tests the following behavior:
* - complete objects does not crash
* - no hard-coded "E" are generated
* - Z moves are correctly generated for both objects
* - no travel moves go outside skirt
* - temperatures are set correctly
*/
TEST_CASE("Extrusion, travels, temperatures", "[GCode]") {
    DynamicPrintConfig config = Slic3r::DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({
        { "gcode_comments", 1 },
        { "complete_objects", 1 },
        { "extrusion_axis", "A" },
        { "start_gcode", "" },  // prevent any default extra Z move
        { "layer_height", 0.4 },
        { "first_layer_height", 0.4 },
        { "temperature", "200" },
        { "first_layer_temperature", "210" },
        { "retract_length", "0" }
    });

    std::vector<double> z_moves;
    Points travel_moves;
    Points extrusions;
    std::vector<double> temps;

	GCodeReader parser;

    Print print;
    Model model;
    Test::init_print({TestMesh::cube_20x20x20}, print, model, config, false, 2);
    std::string gcode = Test::gcode(print);

    if constexpr (debug_files) {
        std::ofstream gcode_file{"sequential_print.gcode"};
        gcode_file << gcode;
    }

    parser.parse_buffer(gcode, [&] (Slic3r::GCodeReader &self, const Slic3r::GCodeReader::GCodeLine &line) {
        INFO("Unexpected E argument");
        CHECK(!line.has_e());

        if (line.has_z() && std::abs(line.dist_Z(self)) > 0) {
            z_moves.emplace_back(line.z());
        }
        if (line.has_x() || line.has_y()) {
            if (line.extruding(self) || line.has_unknown_axis()) {
                extrusions.emplace_back(scaled(line.x()), scaled(line.y()));
            } else if (!extrusions.empty()){ // skip initial travel move to first skirt point
                travel_moves.emplace_back(scaled(line.x()), scaled(line.y()));
            }
        } else if (line.cmd_is("M104") || line.cmd_is("M109")) {
            const std::optional<double> parsed_temperature = parse_axis(line.raw(), "S");
            if (!parsed_temperature) {
                FAIL("Failed to parse temperature!");
            }
            if (temps.empty() || temps.back() != parsed_temperature) {
                temps.emplace_back(*parsed_temperature);
            }
        }
    });

    // Remove last travel_moves returning to origin
    if (travel_moves.back().x() == 0 && travel_moves.back().y() == 0) {
        travel_moves.pop_back();
    }

    const unsigned layer_count = 20 / 0.4;
    INFO("Complete_objects generates the correct number of Z moves.");
    CHECK(z_moves.size() == layer_count * 2);
    auto first_moves = tcb::span{z_moves}.subspan(0, layer_count);
    auto second_moves = tcb::span{z_moves}.subspan(layer_count);

    CHECK( std::vector(first_moves.begin(), first_moves.end()) == std::vector(second_moves.begin(), second_moves.end()));
    const Polygon convex_hull{Geometry::convex_hull(extrusions)};
    INFO("All travel moves happen within skirt.");
    for (const Point& travel_move : travel_moves) {
        CHECK(convex_hull.contains(travel_move));
    }
    INFO("Expected temperature changes");
    CHECK(temps == std::vector<double>{210, 200, 210, 200, 0});
}


TEST_CASE("Used filament", "[GCode]") {
    DynamicPrintConfig config1 = Slic3r::DynamicPrintConfig::full_print_config();
    config1.set_deserialize_strict({
        { "retract_length", "0" },
        { "use_relative_e_distances", 1 },
        { "layer_gcode", "G92 E0\n" },
    });
    Print print1;
    Model model1;
    Test::init_print({TestMesh::cube_20x20x20}, print1, model1, config1);
    Test::gcode(print1);

    DynamicPrintConfig config2 = Slic3r::DynamicPrintConfig::full_print_config();
    config2.set_deserialize_strict({
        { "retract_length", "999" },
        { "use_relative_e_distances", 1 },
        { "layer_gcode", "G92 E0\n" },
    });
    Print print2;
    Model model2;
    Test::init_print({TestMesh::cube_20x20x20}, print2, model2, config2);
    Test::gcode(print2);

    INFO("Final retraction is not considered in total used filament");
    CHECK(print1.print_statistics().total_used_filament == print2.print_statistics().total_used_filament);
}

void check_m73s(Print& print){
    std::vector<double> percent{};
    bool got_100 = false;
    bool extruding_after_100 = 0;

	GCodeReader parser;
    std::string gcode = Slic3r::Test::gcode(print);
    parser.parse_buffer(gcode, [&] (Slic3r::GCodeReader &self, const Slic3r::GCodeReader::GCodeLine &line) {

        if (line.cmd_is("M73")) {
            std::optional<double> p = parse_axis(line.raw(), "P");
            if (!p) {
                FAIL("Failed to parse percent");
            }
            percent.emplace_back(*p);
            got_100 = p == Approx(100);
        }
        if (line.extruding(self) && got_100) {
            extruding_after_100 = true;
        }
    });
    INFO("M73 is never given more than 100%");
    for (const double value : percent) {
        CHECK(value <= 100);
    }
    INFO("No extrusions after M73 P100.");
    CHECK(!extruding_after_100);
}


TEST_CASE("M73s have correct percent values", "[GCode]") {
    DynamicPrintConfig config = Slic3r::DynamicPrintConfig::full_print_config();

    SECTION("Single object") {
        config.set_deserialize_strict({
            {" gcode_flavor", "sailfish" },
            {" raft_layers", 3 },
        });

        Print print;
        Model model;
        Test::init_print({TestMesh::cube_20x20x20}, print, model, config);
        check_m73s(print);
    }

    SECTION("Two copies of single object") {
        config.set_deserialize_strict({
            {" gcode_flavor", "sailfish" },
        });
        Print print;
        Model model;

        Test::init_print({TestMesh::cube_20x20x20}, print, model, config, false, 2);
        check_m73s(print);

        if constexpr (debug_files) {
            std::ofstream gcode_file{"M73_2_copies.gcode"};
            gcode_file << Test::gcode(print);
        }
    }

    SECTION("Two objects") {
        config.set_deserialize_strict({
            {" gcode_flavor", "sailfish" },
        });
        Print print;
        Model model;
        Test::init_print({TestMesh::cube_20x20x20, TestMesh::cube_20x20x20}, print, model, config);
        check_m73s(print);
    }

    SECTION("One layer object") {
        config.set_deserialize_strict({
            {" gcode_flavor", "sailfish" },
        });
        Print print;
        Model model;
        TriangleMesh test_mesh{mesh(TestMesh::cube_20x20x20)};
        const auto layer_height = static_cast<float>(config.opt_float("layer_height"));
        test_mesh.scale(Vec3f{1.0F, 1.0F, layer_height/20.0F});
        Test::init_print({test_mesh}, print, model, config);
        check_m73s(print);

        if constexpr (debug_files) {
            std::ofstream gcode_file{"M73_one_layer.gcode"};
            gcode_file << Test::gcode(print);
        }
    }
}


TEST_CASE("The version of the fork is in the G-code and the settings are read back", "[GCode][ForkVersion]") {
    // The version of PrusaSlicer and the release of the fork with two digits, such as 2.9.8.01.
    const std::string version = FORK_VERSION;
    CHECK(std::regex_match(version, std::regex(R"(\d+\.\d+\.\d+\.(0[1-9]|[1-9]\d))")));
    CHECK(version.substr(0, version.size() - 3) == SLIC3R_VERSION);
    CHECK(std::string(FORK_BUILD_ID) == SLIC3R_APP_NAME "-" + version + "+fork");

    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({ { "perimeters", 7 }, { "output_filename_format", "part {version}.gcode" } });
    Print print;
    Model model;
    init_print({ TestMesh::cube_20x20x20 }, print, model, config);
    CHECK(print.output_filename() == "part " + version + ".gcode");
    const std::string gcode = Test::gcode(print);

    // "; generated by PrusaSlicer 2.9.8+SuperPSlicer-2.9.8.01 on 2026-12-24 at 21:00:00 UTC"
    std::istringstream header(gcode.substr(0, gcode.find('\n')));
    std::vector<std::string> words;
    for (std::string word; header >> word;)
        words.emplace_back(word);
    REQUIRE(words.size() == 10);
    CHECK(words[3] == "PrusaSlicer");
    CHECK(words[4] == SLIC3R_VERSION "+" SLIC3R_APP_NAME "-" + version);
    CHECK(words[5] == "on");
    // PrusaSlicer reads this version from the header.
    const boost::optional<Semver> semver = Semver::parse(words[4]);
    REQUIRE(semver.has_value());
    CHECK(*semver == *Semver::parse(SLIC3R_VERSION));

    // If it can't, it only finds settings in the last 64 kB of the file, not before thumbnails at the end.
    const boost::filesystem::path path = boost::filesystem::temp_directory_path() / boost::filesystem::unique_path("fork-version-%%%%-%%%%.gcode");
    {
        boost::nowide::ofstream file(path.string(), std::ios::binary);
        file << gcode;
        for (int i = 0; i < 2000; ++ i)
            file << "; " << std::string(76, 'A') << "\n";
    }
    DynamicPrintConfig loaded;
    CHECK_NOTHROW(loaded.load_from_gcode_file(path.string(), ForwardCompatibilitySubstitutionRule::Disable));
    boost::filesystem::remove(path);
    REQUIRE(loaded.has("perimeters"));
    CHECK(loaded.opt_int("perimeters") == 7);
}

TEST_CASE("M73 P0 is the first line if the progress is reported by M73", "[GCode][M73Start]") {
    auto slice = [](std::initializer_list<ConfigBase::SetDeserializeItem> items) {
        DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
        config.set_deserialize_strict({ { "gcode_flavor", "klipper" }, { "start_gcode", "PRINT_START" } });
        config.set_deserialize_strict(items);
        return Test::slice({ TestMesh::cube_20x20x20 }, config);
    };
    auto first_line = [](const std::string &gcode) { return gcode.substr(0, gcode.find('\n')); };
    auto count_p0   = [](const std::string &gcode) {
        size_t n = 0;
        // Lines only, not the custom G-code in the configuration block.
        std::istringstream lines(gcode);
        for (std::string line; std::getline(lines, line);)
            if (line.rfind("M73 P0", 0) == 0)
                ++ n;
        return n;
    };

    SECTION("Not without M73") {
        const std::string gcode = slice({ { "layer_gcode", "; M73 P5\nM730\n" } });
        CHECK(first_line(gcode).rfind("; generated by", 0) == 0);
        CHECK(count_p0(gcode) == 0);
    }
    SECTION("remaining_times with Klipper: without the remaining time, once") {
        const std::string gcode = slice({ { "remaining_times", 1 } });
        CHECK(first_line(gcode) == "M73 P0");
        CHECK(gcode.find("; generated by") == first_line(gcode).size() + 1);
        CHECK(gcode.find("\nM73 P0\n") == std::string::npos);
        CHECK(gcode.find("_GP_FIRST_LINE_M73_PLACEHOLDER") == std::string::npos);
    }
    SECTION("remaining_times: with the remaining time, once") {
        const std::string gcode = slice({ { "gcode_flavor", "marlin2" }, { "silent_mode", 0 }, { "remaining_times", 1 } });
        CHECK(first_line(gcode).rfind("M73 P0 R", 0) == 0);
        CHECK(gcode.find("; generated by") == first_line(gcode).size() + 1);
        CHECK(gcode.find("_GP_FIRST_LINE_M73_PLACEHOLDER") == std::string::npos);
    }
    SECTION("M73 in the layer change G-code") {
        CHECK(first_line(slice({ { "layer_gcode", ";AFTER_LAYER_CHANGE\nM73 P{round(100 * layer_num / total_layer_count)}\n" } })) == "M73 P0");
    }
    SECTION("M73 in the start G-code") {
        const std::string gcode = slice({ { "start_gcode", "PRINT_START\nM73 P0" } });
        CHECK(first_line(gcode) == "M73 P0");
        CHECK(count_p0(gcode) == 2);
    }
}

// Doc section 60.
TEST_CASE("Klipper: progress in steps of 0.1 %", "[GCode][KlipperProgress]") {
    struct Progress {
        std::vector<std::string> values;
        // With anything after the percentage, such as the remaining time.
        size_t                   with_more { 0 };
        size_t                   layers { 0 };
    };
    auto progress = [](const std::string &flavor, bool remaining_times) {
        DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
        config.set_deserialize_strict({ { "gcode_flavor", flavor }, { "remaining_times", remaining_times ? "1" : "0" } });
        Progress           out;
        std::istringstream lines(Test::slice({ TestMesh::cube_20x20x20 }, config));
        for (std::string line; std::getline(lines, line);)
            if (line.rfind("M73 P", 0) == 0) {
                const std::string value = line.substr(5);
                out.with_more += value.find_first_not_of("0123456789.") != std::string::npos;
                out.values.emplace_back(value.substr(0, value.find(' ')));
            } else if (line.rfind(";LAYER_CHANGE", 0) == 0)
                ++ out.layers;
        return out;
    };

    const Progress klipper = progress("klipper", true);
    REQUIRE(klipper.values.size() > 2);
    CHECK(klipper.with_more == 0);
    CHECK(klipper.values.front() == "0");
    CHECK(klipper.values.back() == "100");
    // Also in the middle of the layers.
    CHECK(klipper.values.size() > 2 * klipper.layers);
    CHECK(klipper.values.size() <= 1002);
    size_t wrong = 0, not_rising = 0, decimals = 0;
    for (size_t i = 0; i < klipper.values.size(); ++ i) {
        const std::string &value = klipper.values[i];
        // At most one decimal, never .0
        wrong    += ! std::regex_match(value, std::regex(R"(\d{1,3}(\.[1-9])?)"));
        decimals += value.find('.') != std::string::npos;
        // The last move may already have reached 100 %.
        if (i > 0 && i + 1 < klipper.values.size())
            not_rising += std::stod(value) <= std::stod(klipper.values[i - 1]);
    }
    CHECK(wrong == 0);
    CHECK(not_rising == 0);
    CHECK(decimals > klipper.values.size() / 2);

    // The others as PrusaSlicer: whole percents and the remaining time.
    const Progress marlin = progress("marlin2", true);
    REQUIRE(! marlin.values.empty());
    CHECK(marlin.with_more == marlin.values.size());
    CHECK(std::none_of(marlin.values.begin(), marlin.values.end(), [](const std::string &value) { return value.find('.') != std::string::npos; }));
    CHECK(progress("klipper", false).values.empty());
}

TEST_CASE("M201 for acceleation reset", "[GCode]") {
    DynamicPrintConfig config = Slic3r::DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({
	    { "gcode_flavor", "repetier" },
        { "default_acceleration", 1337 },
    });

	GCodeReader parser;
    std::string gcode = Slic3r::Test::slice({TestMesh::cube_with_hole}, config);

    bool has_accel = false;
    bool has_m204 = false;

    parser.parse_buffer(gcode, [&] (Slic3r::GCodeReader &self, const Slic3r::GCodeReader::GCodeLine &line) {
        if (line.cmd_is("M201") && line.has_x() && line.has_y()) {
            if (line.x() == 1337 && line.y() == 1337) {
                has_accel = true;
            }
        }
        if (line.cmd_is("M204") && line.raw().find('S') != std::string::npos) {
            has_m204 = true;
        }
    });

    INFO("M201 is generated for repetier firmware.");
    CHECK(has_accel);
    INFO("M204 is not generated for repetier firmware");
    CHECK(!has_m204);
}

// Fork, as SuperSlicer: no M141 / M191 with the Klipper flavor (Klipper answers "Unknown command"), other flavors as stock.
TEST_CASE("Chamber temperature commands are not emitted for Klipper", "[GCode][ChamberTemperature]") {
    auto chamber_commands = [](const std::string &flavor) {
        const std::string gcode = Test::slice({ TestMesh::cube_20x20x20 }, {
            { "gcode_flavor",                flavor },
            { "chamber_temperature",         "50" },
            { "chamber_minimal_temperature", "40" },
        });
        return int(gcode.find("M141") != std::string::npos) + int(gcode.find("M191") != std::string::npos);
    };
    CHECK(chamber_commands("klipper") == 0);
    CHECK(chamber_commands("marlin2") == 2);
}

TEST_CASE("Thumbnails at the end of the G-code file", "[GCode][ThumbnailsEndFile]") {
    // No renderer in the tests: a callback returns a plain 16x16 picture.
    ThumbnailsGeneratorCallback thumbnail_cb = [](const ThumbnailsParams &params) {
        ThumbnailsList out;
        for (const Vec2d &size : params.sizes) {
            ThumbnailData data;
            data.set(unsigned(size.x()), unsigned(size.y()));
            std::fill(data.pixels.begin(), data.pixels.end(), (unsigned char)200);
            out.push_back(std::move(data));
        }
        return out;
    };
    auto export_with = [&thumbnail_cb](bool end_file) {
        Print print;
        Model model;
        Test::init_print({ TestMesh::cube_20x20x20 }, print, model, {
            { "thumbnails",          "16x16/PNG" },
            { "thumbnails_end_file", end_file },
        });
        print.process();
        const boost::filesystem::path path = boost::filesystem::unique_path();
        print.export_gcode(path.string(), nullptr, thumbnail_cb);
        boost::nowide::ifstream in(path.string());
        std::string gcode((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
        in.close();
        boost::nowide::remove(path.string().c_str());
        return gcode;
    };
    const std::string front = export_with(false);
    const std::string end   = export_with(true);
    const size_t first_move_front = front.find("\nG1 ");
    const size_t first_move_end   = end.find("\nG1 ");
    // At the front (stock): before the first move.
    REQUIRE(front.find("; thumbnail begin 16x16") != std::string::npos);
    CHECK(front.find("; thumbnail begin 16x16") < first_move_front);
    // At the end: after the config block, once, and the header is shorter by the thumbnail.
    REQUIRE(end.find("; thumbnail begin 16x16") != std::string::npos);
    CHECK(end.find("; thumbnail begin 16x16") > end.find("; prusaslicer_config = end"));
    CHECK(end.find("; thumbnail begin 16x16") == end.rfind("; thumbnail begin 16x16"));
    CHECK(first_move_end < first_move_front);
}

TEST_CASE("Seam placer is reused between exports when only G-code options change", "[SeamPlacerCache]") {
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({ { "seam_position", "aligned" } });
    Print print;
    Model model;
    Test::init_print({ TestMesh::cube_with_hole }, print, model, config);
    Test::gcode(print);
    const std::shared_ptr<SeamPlacerCache> first = print.seam_placer_cache();
    REQUIRE(first);

    auto fresh = [](const DynamicPrintConfig &config) {
        Print print;
        Model model;
        Test::init_print({ TestMesh::cube_with_hole }, print, model, config);
        return Test::gcode(print);
    };
    auto without_header = [](const std::string &gcode) { return gcode.substr(gcode.find('\n')); };

    SECTION("fan speed: reused, same G-code as a fresh slice") {
        config.set_deserialize_strict({ { "max_fan_speed", "60" }, { "external_perimeter_speed", "33" } });
        print.apply(model, config);
        const std::string gcode = Test::gcode(print);
        CHECK(print.seam_placer_cache() == first);
        CHECK(without_header(gcode) == without_header(fresh(config)));
    }
    SECTION("seam position: rebuilt") {
        config.set_deserialize_strict({ { "seam_position", "rear" } });
        print.apply(model, config);
        const std::string gcode = Test::gcode(print);
        CHECK(print.seam_placer_cache() != first);
        CHECK(without_header(gcode) == without_header(fresh(config)));
    }
    SECTION("seam painting: rebuilt") {
        ModelVolume &volume = *model.objects.front()->volumes.front();
        TriangleSelector selector(volume.mesh());
        selector.set_facet(0, TriangleStateType::ENFORCER);
        volume.seam_facets.set(selector);
        print.apply(model, config);
        Test::gcode(print);
        CHECK(print.seam_placer_cache() != first);
    }
    SECTION("external perimeter width: rebuilt") {
        config.set_deserialize_strict({ { "external_perimeter_extrusion_width", "0.6" } });
        print.apply(model, config);
        const std::string gcode = Test::gcode(print);
        CHECK(print.seam_placer_cache() != first);
        CHECK(without_header(gcode) == without_header(fresh(config)));
    }
    SECTION("staggered inner seams: rebuilt") {
        config.set_deserialize_strict({ { "staggered_inner_seams", "1" } });
        print.apply(model, config);
        Test::gcode(print);
        CHECK(print.seam_placer_cache() != first);
    }
}
