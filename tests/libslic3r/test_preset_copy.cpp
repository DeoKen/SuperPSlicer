#include <catch2/catch_test_macros.hpp>

#include <boost/filesystem.hpp>
#include <boost/nowide/fstream.hpp>

#include "libslic3r/PresetBundle.hpp"
#include "libslic3r/PresetCopy.hpp"
#include "libslic3r/Utils.hpp"

using namespace Slic3r;
namespace fs = boost::filesystem;

namespace {

// A data folder of its own, with user profiles "A", "B", "C" of a type.
struct Profiles
{
    fs::path     dir { fs::temp_directory_path() / fs::unique_path("preset-copy-%%%%%%%%") };
    std::string  old_data_dir { data_dir() };
    PresetBundle bundle;

    Profiles(Preset::Type type)
    {
        set_data_dir(dir.string());
        PresetCollection &presets = bundle.get_presets(type);
        fs::create_directories(dir / presets.section_name());
        for (const char *name : { "A", "B", "C" }) {
            const fs::path     file   = dir / presets.section_name() / (std::string(name) + ".ini");
            DynamicPrintConfig config = presets.default_preset().config;
            Preset            &preset = presets.load_preset(file.string(), name, config, false);
            preset.save();
        }
    }
    ~Profiles()
    {
        set_data_dir(old_data_dir);
        boost::system::error_code ec;
        fs::remove_all(dir, ec);
    }

    static DynamicPrintConfig read(const fs::path &file)
    {
        DynamicPrintConfig config;
        config.load_from_ini(file.string(), ForwardCompatibilitySubstitutionRule::Disable);
        return config;
    }
};

} // namespace

TEST_CASE("Copy settings to several profiles", "[PresetCopy]")
{
    Profiles          profiles(Preset::TYPE_PRINT);
    PresetCollection &prints = profiles.bundle.prints;
    const fs::path    folder = profiles.dir / "print";
    REQUIRE(prints.select_preset_by_name("B", true));

    DynamicPrintConfig source = prints.find_preset("A", false, false)->config;
    source.set_deserialize_strict({ { "perimeter_speed", "123" }, { "perimeters", "7" }, { "compatible_printers_condition", "x==1" } });

    SECTION("Only the ticked settings of the ticked profiles change, in memory and on disk") {
        const PresetCopyResult result = copy_settings_to_presets(prints, source, { "B", "C" }, { "perimeter_speed" }, false);
        CHECK(result.error.empty());
        CHECK(result.changed == std::vector<std::string>{ "B", "C" });
        for (const char *name : { "B", "C" }) {
            CHECK(prints.find_preset(name, false, false)->config.opt_float("perimeter_speed") == 123.);
            const DynamicPrintConfig saved = Profiles::read(folder / (std::string(name) + ".ini"));
            CHECK(saved.opt_float("perimeter_speed") == 123.);
            CHECK(saved.opt_int("perimeters") != 7);
            CHECK(saved.opt_string("compatible_printers_condition").empty());
        }
        CHECK(Profiles::read(folder / "A.ini").opt_float("perimeter_speed") != 123.);
        // The profile open in the settings tabs shows the new value and has no unsaved changes.
        CHECK(prints.get_edited_preset().name == "B");
        CHECK(prints.get_edited_preset().config.opt_float("perimeter_speed") == 123.);
        CHECK_FALSE(prints.current_is_dirty());
        // The backup has the old values.
        REQUIRE(fs::exists(fs::path(result.backup) / "print" / "C.ini"));
        CHECK(Profiles::read(fs::path(result.backup) / "print" / "C.ini").opt_float("perimeter_speed") != 123.);

        // Again: nothing to do, no second backup.
        const PresetCopyResult again = copy_settings_to_presets(prints, source, { "B", "C" }, { "perimeter_speed" }, false);
        CHECK(again.error.empty());
        CHECK(again.changed.empty());
        CHECK(again.backup.empty());
    }
    SECTION("Nothing changes when one of the profiles can't be changed") {
        const auto unchanged = [&]() {
            CHECK(Profiles::read(folder / "C.ini").opt_float("perimeter_speed") != 123.);
            CHECK(prints.find_preset("C", false, false)->config.opt_float("perimeter_speed") != 123.);
        };
        CHECK_FALSE(copy_settings_to_presets(prints, source, { "C", "missing" }, { "perimeter_speed" }, false).error.empty());
        unchanged();
        CHECK_FALSE(copy_settings_to_presets(prints, source, { "C", prints.default_preset().name }, { "perimeter_speed" }, false).error.empty());
        unchanged();
        CHECK_FALSE(copy_settings_to_presets(prints, source, { "C" }, { "perimeter_speed", "inherits" }, false).error.empty());
        unchanged();
        // Unsaved changes of a target.
        prints.get_edited_preset().config.set_deserialize_strict("perimeters", "9");
        CHECK_FALSE(copy_settings_to_presets(prints, source, { "C", "B" }, { "perimeter_speed" }, false).error.empty());
        unchanged();
        CHECK(prints.get_edited_preset().config.opt_int("perimeters") == 9);
        // Of another profile they don't matter, and stay.
        CHECK(copy_settings_to_presets(prints, source, { "C" }, { "perimeter_speed" }, false).error.empty());
        CHECK(prints.find_preset("C", false, false)->config.opt_float("perimeter_speed") == 123.);
        CHECK(prints.get_edited_preset().config.opt_int("perimeters") == 9);
    }
}

TEST_CASE("Copy settings to a printer with another number of extruders", "[PresetCopy]")
{
    Profiles          profiles(Preset::TYPE_PRINTER);
    PresetCollection &printers = profiles.bundle.printers;
    printers.find_preset("B", false, false)->config.set_deserialize_strict({ { "nozzle_diameter", "0.4,0.6" }, { "retract_length", "1,2" } });
    printers.find_preset("B", false, false)->config.set_num_extruders(2);
    DynamicPrintConfig source = printers.find_preset("A", false, false)->config;
    source.set_deserialize_strict({ { "retract_length", "0.5" }, { "klipper_max_accel", "12345" } });

    const PresetCopyResult result = copy_settings_to_presets(printers, source, { "B", "C" }, { "retract_length", "klipper_max_accel" }, false);
    CHECK(result.error.empty());
    CHECK(result.changed.size() == 2);
    const DynamicPrintConfig &b = printers.find_preset("B", false, false)->config;
    CHECK(b.option<ConfigOptionFloats>("nozzle_diameter")->values == std::vector<double>{ 0.4, 0.6 });
    CHECK(b.option<ConfigOptionFloats>("retract_length")->values.size() == 2);
    CHECK(b.option<ConfigOptionFloats>("retract_length")->values.front() == 0.5);
    CHECK(b.opt_float("klipper_max_accel") == 12345.);
    CHECK(printers.find_preset("C", false, false)->config.option<ConfigOptionFloats>("retract_length")->values == std::vector<double>{ 0.5 });
}

TEST_CASE("Copy adaptive pressure advance measurements", "[PresetCopy]")
{
    const std::string source = "; nozzle 0.4\n0.03,4,3000\n0.02,8,3000\n0.025,4,5500\n";
    const std::string target = "; nozzle 0.4\n0.05,4,3000\n; my note\n0.01,4,25000\n; nozzle 0.6\n0.04,9,3000\n";

    // Replace: the source's measurements, the other nozzle stays.
    CHECK(adaptive_pa_model_copy(target, source, false) == source + "; nozzle 0.6\n0.04,9,3000\n");
    // Add: also the target's acceleration the source doesn't have, sorted, and its note.
    CHECK(adaptive_pa_model_copy(target, source, true) ==
          "; nozzle 0.4\n; my note\n0.03,4,3000\n0.02,8,3000\n0.025,4,5500\n0.01,4,25000\n; nozzle 0.6\n0.04,9,3000\n");
    // Into a filament without measurements (OrcaSlicer's placeholder).
    CHECK(adaptive_pa_model_copy("0,0,0\n", source, false) == source);
    CHECK(adaptive_pa_model_copy("", source, true) == source);
    // From a filament without measurements: nothing gets lost.
    CHECK(adaptive_pa_model_copy(target, "", false) == target);
    CHECK(adaptive_pa_model_copy(target, "0,0,0\n", false) == target);
    CHECK(adaptive_pa_model_copy(target, "; nozzle 0.4\n", false) == target);
    // Copied twice: the same.
    const std::string once = adaptive_pa_model_copy(target, source, true);
    CHECK(adaptive_pa_model_copy(once, source, true) == once);

    // Through the profiles.
    Profiles          profiles(Preset::TYPE_FILAMENT);
    PresetCollection &filaments = profiles.bundle.filaments;
    const auto        model     = [&filaments](const char *name) -> std::string& {
        return filaments.find_preset(name, false, false)->config.option<ConfigOptionStrings>("adaptive_pressure_advance_model", true)->values.front(); };
    model("A") = source;
    model("B") = target;
    const PresetCopyResult result = copy_settings_to_presets(filaments, filaments.find_preset("A", false, false)->config, { "B", "C" },
                                                             { "adaptive_pressure_advance_model" }, true);
    CHECK(result.changed.size() == 2);
    CHECK(model("B") == once);
    CHECK(model("C") == source);
    CHECK(Profiles::read(profiles.dir / "filament" / "B.ini").option<ConfigOptionStrings>("adaptive_pressure_advance_model")->values.front() == once);
}
