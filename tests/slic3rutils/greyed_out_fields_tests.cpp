// Why a field is greyed out (doc/Fork features.md, section 57).

#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>

#include <map>
#include <memory>
#include <random>
#include <set>
#include <string>
#include <vector>

#include "libslic3r/PrintConfig.hpp"
#include "slic3r/GUI/ConfigManipulation.hpp"
#include "slic3r/GUI/GreyedOutFields.hpp"
#include "slic3r/GUI/GUI.hpp"

using namespace Slic3r;
using namespace Slic3r::GUI;

namespace {

using Fields = std::map<std::pair<std::string, int>, bool>;

// The fields with a rule, and if they can be used.
Fields run_rules(Preset::Type type, DynamicPrintConfig& config)
{
    Fields      fields;
    ToggleField toggle = [&fields](const std::string& key, bool enable, int index) { fields[{ key, std::max(index, 0) }] = enable; };
    if (type == Preset::TYPE_PRINT)
        ConfigManipulation(nullptr, toggle, nullptr).toggle_print_fff_options(&config, config);
    else if (type == Preset::TYPE_SLA_PRINT)
        ConfigManipulation(nullptr, toggle, nullptr).toggle_print_sla_options(&config);
    else if (type == Preset::TYPE_FILAMENT) {
        toggle_filament_fields(config, config, toggle);
        for (const auto& [title, keys] : filament_overrides_option_keys)
            for (const std::string& key : keys)
                fields[{ key, 0 }] = filament_override_usable(config, key) && !config.option(key)->is_nil();
    } else
        toggle_printer_fields(config, config.option<ConfigOptionFloats>("nozzle_diameter")->size(), toggle);
    return fields;
}

DynamicPrintConfig default_settings(Preset::Type type = Preset::TYPE_PRINT)
{
    DynamicPrintConfig config;
    if (type == Preset::TYPE_SLA_PRINT)
        config.apply(SLAFullPrintConfig::defaults());
    else {
        config = DynamicPrintConfig::full_print_config();
        // The settings that override the ones of the printer are only in the filament profiles.
        for (const std::string& key : Preset::filament_options())
            config.option(key, true);
    }
    return config;
}

std::string reason(Preset::Type type, const DynamicPrintConfig& config, const std::string& key, int index = 0)
{
    return into_u8(find_greyed_out_reason(type, config, key, index).text());
}

// Another value for some of the switches, choices and numbers.
void change_randomly(DynamicPrintConfig& config, std::mt19937& random)
{
    for (const std::string& key : config.keys()) {
        if (random() % 3 != 0)
            continue;
        const ConfigOptionDef* def    = print_config_def.get(key);
        ConfigOption*          option = config.option(key);
        if (option->nullable() && random() % 2) {
            option->deserialize("nil");
            continue;
        }
        switch (option->type()) {
        case coBool:    static_cast<ConfigOptionBool*>(option)->value = random() % 2; break;
        case coBools:   for (unsigned char& value : static_cast<ConfigOptionVector<unsigned char>*>(option)->values) value = random() % 2; break;
        case coInt:     static_cast<ConfigOptionInt*>(option)->value = int(random() % 4); break;
        case coFloat:   static_cast<ConfigOptionFloat*>(option)->value = 0.5 * (random() % 4); break;
        case coFloats:
            if (key != "nozzle_diameter")
                for (double& value : static_cast<ConfigOptionVector<double>*>(option)->values)
                    value = 0.5 * (random() % 4);
            break;
        case coPercent: static_cast<ConfigOptionPercent*>(option)->value = 20. * (random() % 6); break;
        case coEnum:    option->setInt(def->enum_def->index_to_enum(int(random() % def->enum_def->values().size()))); break;
        default:        break;
        }
    }
}

// Changes the settings as the text says, such as: "Default acceleration" above 0 (now 0). False if the text can't be followed.
bool do_what_it_says(DynamicPrintConfig& config, const GreyedOutReason::Need& need)
{
    const ConfigOptionDef& def    = *print_config_def.get(need.opt_key);
    ConfigOption&          option = *config.option(need.opt_key);
    // The same for all extruders.
    auto repeat = [&option](const std::string& value) {
        std::string values = value;
        if (option.is_vector() && value != "nil")
            for (size_t i = 1; i < static_cast<const ConfigOptionVectorBase&>(option).size(); ++i)
                values += "," + value;
        return values;
    };
    auto set = [&option, &repeat](const std::string& value) { return option.deserialize(repeat(value)); };

    std::string text = into_u8(need.text);
    if (text == "the box in front of it ticked")
        return set("1");
    // Behind the name of the setting, without the value it has now.
    const size_t name_end = text.find("\" ");
    if (name_end == std::string::npos)
        return false;
    text = text.substr(name_end + 2);
    text = text.substr(0, text.find(" (now "));
    auto starts_with = [&text](const std::string& words) {
        if (text.compare(0, words.size(), words) != 0)
            return false;
        text.erase(0, words.size());
        return true;
    };
    if (text == "on" || text == "off")
        return set(text == "on" ? "1" : "0");
    if (text == "filled in" || text == "empty")
        return set(text == "empty" ? "" : "x");
    if (text == "set")
        return set("1");
    if (text == "without its box ticked")
        return set("nil");

    if (option.type() == coEnum || option.type() == coEnums) {
        const bool other = starts_with("other than ");
        if (! other && ! starts_with("= "))
            return false;
        // The first choice that is named, or the first one that isn't.
        for (int i = 0; i < int(def.enum_def->values().size()); ++i) {
            const std::string label = def.enum_def->label(i);
            const bool        named = text.compare(0, label.size(), label) == 0 &&
                                      (text.size() == label.size() || text.compare(label.size(), 2, ", ") == 0 || text.compare(label.size(), 4, " or ") == 0);
            if (named != other) {
                std::unique_ptr<ConfigOption> with_names(def.create_empty_option());
                if (! with_names->deserialize(repeat(def.enum_def->value(i))))
                    return false;
                option.set(with_names.get());
                return true;
            }
        }
        return false;
    }

    // A number, one that is just enough.
    const bool   whole  = option.type() == coInt || option.type() == coInts;
    const double little = whole ? 1. : 0.001;
    const bool   above  = starts_with("above "), below = starts_with("below ");
    if (! above && ! below && ! starts_with("at least ") && ! starts_with("at most ") && ! starts_with("= "))
        return false;
    const double number = std::stod(text) + (above ? little : below ? - little : 0.);
    if (need.opt_key == "nozzle_diameter") {
        config.set_key_value("nozzle_diameter", new ConfigOptionFloats(size_t(number), 0.4));
        return true;
    }
    return set(whole ? std::to_string(int(number)) : std::to_string(number));
}

} // namespace

TEST_CASE("Greyed out fields: the promised texts", "[GreyedOutFields]")
{
    DynamicPrintConfig config = default_settings();

    SECTION("a number") {
        config.set("default_acceleration", 0.);
        CHECK(reason(Preset::TYPE_PRINT, config, "bridge_acceleration") == "\"Default acceleration\" above 0 (now 0)");
        config.set("default_acceleration", 3000.);
        CHECK(reason(Preset::TYPE_PRINT, config, "bridge_acceleration").empty());
    }
    SECTION("a choice") {
        config.set_key_value("perimeter_generator", new ConfigOptionEnum<PerimeterGeneratorType>(PerimeterGeneratorType::Arachne));
        CHECK(reason(Preset::TYPE_PRINT, config, "thin_walls") == "\"Perimeter generator\" = Classic (now Arachne)");
        config.set_key_value("perimeter_generator", new ConfigOptionEnum<PerimeterGeneratorType>(PerimeterGeneratorType::Classic));
        CHECK(reason(Preset::TYPE_PRINT, config, "thin_walls").empty());
    }
    SECTION("two settings together") {
        config.set("brim_ears", false);
        config.set_key_value("brim_type", new ConfigOptionEnum<BrimType>(btNoBrim));
        CHECK(reason(Preset::TYPE_PRINT, config, "brim_ears_max_angle") ==
              "\"Brim type\" = Outer brim only or Outer and inner brim (now No brim),\nand \"Brim ears\" on");
        // The one that can be changed right away comes first.
        CHECK(reason(Preset::TYPE_PRINT, config, "brim_ears") == "\"Brim type\" = Outer brim only or Outer and inner brim (now No brim)");
    }
    SECTION("one of two settings") {
        config.set("support_material", false);
        config.set("raft_layers", 0);
        CHECK(reason(Preset::TYPE_PRINT, config, "support_material_spacing") == "\"Generate support material\" on,\nor \"Raft layers\" above 0 (now 0)");
        // And a third one.
        config.set_key_value("support_material_style", new ConfigOptionEnum<SupportMaterialStyle>(smsOrganic));
        CHECK(reason(Preset::TYPE_PRINT, config, "support_material_closing_radius") ==
              "\"Generate support material\" on or \"Raft layers\" above 0 (now 0),\nand \"Style\" = Snug (now Organic)");
    }
    SECTION("a name that makes sense without the group") {
        config.set("wipe_tower", false);
        CHECK(reason(Preset::TYPE_PRINT, config, "wipe_tower_width") == "\"Wipe tower\" on");
    }
    SECTION("the box in front of a filament override") {
        config.set_deserialize_strict("filament_retract_speed", "nil");
        CHECK(reason(Preset::TYPE_FILAMENT, config, "filament_retract_speed") == "the box in front of it ticked");
    }
    SECTION("the number of extruders") {
        CHECK(reason(Preset::TYPE_PRINTER, config, "toolchange_gcode") == "\"Extruders\" at least 2 (now 1)");
    }
    SECTION("nothing to say about other fields") {
        CHECK(reason(Preset::TYPE_PRINT, config, "layer_height").empty());
        CHECK(reason(Preset::TYPE_PRINT, config, "no such setting").empty());
    }
}

TEST_CASE("Greyed out fields: every extruder has its own reason", "[GreyedOutFields]")
{
    DynamicPrintConfig config = default_settings();
    config.set_key_value("nozzle_diameter", new ConfigOptionFloats{ 0.4, 0.4 });
    config.set_num_extruders(2);
    config.set_key_value("travel_ramping_lift", new ConfigOptionBools{ false, true });
    CHECK(reason(Preset::TYPE_PRINTER, config, "retract_lift", 0).empty());
    CHECK(reason(Preset::TYPE_PRINTER, config, "retract_lift", 1) == "\"Use ramping lift\" off");
    CHECK_FALSE(reason(Preset::TYPE_PRINTER, config, "travel_max_lift", 0).empty());
    CHECK(reason(Preset::TYPE_PRINTER, config, "travel_max_lift", 1).empty());
}

TEST_CASE("Greyed out fields: each one has a reason, and doing what it says enables it", "[GreyedOutFields]")
{
    // PrusaSlicer always greys these out, they do nothing with their kind of supports: there is nothing to say.
    const std::set<std::string> never_usable { "support_pillar_widening_factor", "support_max_weight_on_model", "branchingsupport_max_bridges_on_pillar",
        "branchingsupport_pillar_connection_mode", "branchingsupport_max_pillar_link_distance" };

    const Preset::Type       type = GENERATE(Preset::TYPE_PRINT, Preset::TYPE_FILAMENT, Preset::TYPE_PRINTER, Preset::TYPE_SLA_PRINT);
    std::mt19937             random(42);
    int                      greyed_out = 0;
    std::vector<std::string> problems;
    for (int round = 0; round < 12; ++round) {
        DynamicPrintConfig config = default_settings(type);
        if (round > 0)
            change_randomly(config, random);
        const DynamicPrintConfig before = config;
        for (const auto& [field, usable] : run_rules(type, config)) {
            const GreyedOutReason why = find_greyed_out_reason(type, config, field.first, field.second);
            const std::string     at  = "round " + std::to_string(round) + ", " + field.first + "#" + std::to_string(field.second) + ": ";
            if (why.empty() != (usable || never_usable.count(field.first) > 0))
                problems.emplace_back(at + (usable ? "usable, but: " + into_u8(why.text()) : "no reason found"));
            if (! usable)
                ++greyed_out;
            for (const std::vector<GreyedOutReason::Need>& way : why.ways) {
                DynamicPrintConfig    changed = config;
                std::set<std::string> keys;
                for (const GreyedOutReason::Need& need : way)
                    if (! keys.insert(need.opt_key).second || ! do_what_it_says(changed, need))
                        problems.emplace_back(at + "can't be followed: " + into_u8(need.text));
                if (way.empty() || ! run_rules(type, changed).at(field))
                    problems.emplace_back(at + "doesn't help: " + into_u8(why.text()));
            }
        }
        // Only a copy is tried.
        if (! (config == before))
            problems.emplace_back("round " + std::to_string(round) + ": the settings were changed");
    }
    std::string text;
    for (size_t i = 0; i < std::min(problems.size(), size_t(25)); ++i)
        text += "\n" + problems[i];
    INFO(problems.size() << " problems, " << greyed_out << " greyed out fields" << text);
    CHECK(problems.empty());
    CHECK(greyed_out > 10);
}
