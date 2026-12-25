#include "GreyedOutFields.hpp"

#include <algorithm>
#include <cmath>
#include <future>
#include <map>
#include <memory>
#include <random>
#include <set>

#include <boost/algorithm/string/predicate.hpp>

#include "LocalesUtils.hpp"
#include "libslic3r/PresetBundle.hpp"
#include "libslic3r/PrintConfig.hpp"

#include "ConfigManipulation.hpp"
#include "GUI_App.hpp"
#include "I18N.hpp"
#include "Search.hpp"
#include "Tab.hpp"
#include "format.hpp"

namespace Slic3r { namespace GUI {

// ---- The rules ----

const std::vector<std::pair<std::string, std::vector<std::string>>> filament_overrides_option_keys {
    {"Travel lift", {
        "filament_retract_lift",
        "filament_travel_ramping_lift",
        "filament_travel_max_lift",
        "filament_travel_slope",
        "filament_travel_lift_before_obstacle",
        "filament_retract_lift_above",
        "filament_retract_lift_below"
    }},
    {"Retraction", {
        "filament_retract_length",
        "filament_retract_speed",
        "filament_deretract_speed",
        "filament_retract_restart_extra",
        "filament_retract_before_travel",
        "filament_retract_layer_change",
        "filament_wipe",
        "filament_retract_before_wipe",
    }},
    {"Retraction when tool is disabled", {
        "filament_retract_length_toolchange",
        "filament_retract_restart_extra_toolchange"
    }},
    {"Seams", {
        "filament_seam_gap_distance"
    }}
};

bool filament_override_usable(const DynamicPrintConfig& config, const std::string& opt_key)
{
    const int extruder_idx = 0; // #ys_FIXME

    // Not overridden, or overridden with a value above 0.
    auto nil_or_positive = [&config, extruder_idx](const char* key) {
        return config.option(key)->is_nil() || config.option<ConfigOptionFloats>(key)->get_at(extruder_idx) > 0;
    };

    std::string group;
    for (const auto& [title, keys] : filament_overrides_option_keys)
        if (std::find(keys.begin(), keys.end(), opt_key) != keys.end())
            group = title;

    if (group == "Retraction" && opt_key != "filament_retract_length")
        return nil_or_positive("filament_retract_length");

    if (group == "Travel lift") {
        const bool ramping_lift_nil = config.option("filament_travel_ramping_lift")->is_nil();
        const bool ramping_lift_on  = ! ramping_lift_nil && config.opt_bool("filament_travel_ramping_lift", extruder_idx);
        if (opt_key == "filament_retract_lift")
            return ! ramping_lift_on;
        if (opt_key == "filament_retract_lift_above" || opt_key == "filament_retract_lift_below")
            return nil_or_positive("filament_travel_max_lift") || nil_or_positive("filament_retract_lift");
        if (opt_key != "filament_travel_ramping_lift")
            return ramping_lift_nil || ramping_lift_on;
    }
    return true;
}

void toggle_filament_fields(const DynamicPrintConfig& config, const DynamicPrintConfig& printer_config, const ToggleField& toggle)
{
    auto toggle_option = [&toggle](const std::string& opt_key, bool enable) { toggle(opt_key, enable, -1); };

    // Cooling
    bool cooling = config.opt_bool("cooling", 0);
    bool fan_always_on = cooling || config.opt_bool("fan_always_on", 0);

    for (auto el : { "fan_below_layer_time", "slowdown_below_layer_time", "min_print_speed", "cooling_slowdown_logic" })
        toggle_option(el, cooling);

    // default_fan_speed replaces "fan always on" + min_fan_speed when set.
    const bool has_default_fan_speed = config.opt_int("default_fan_speed", 0) >= 0;
    toggle_option("min_fan_speed", fan_always_on && ! has_default_fan_speed);
    toggle_option("fan_always_on", ! has_default_fan_speed);
    // max_fan_speed is only the target of the short layer fan speed-up (CoolingBuffer::apply_layer_cooldown()):
    // with a default fan speed it needs "enable fan below", without it also "slow down below" sets the fan to max.
    const bool fan_below      = config.opt_int("fan_below_layer_time", 0) > 0;
    const bool slowdown_below = config.opt_int("slowdown_below_layer_time", 0) > 0;
    toggle_option("max_fan_speed", cooling && (fan_below || (! has_default_fan_speed && slowdown_below)));
    for (auto el : { "disable_fan_first_layers", "full_fan_speed_layer" })
        toggle_option(el, fan_always_on || has_default_fan_speed);

    // The dynamic overhang fan speeds replace the overhang perimeters fan speed.
    const bool dynamic_fan_speeds = config.opt_bool("enable_dynamic_fan_speeds", 0);
    toggle_option("overhangs_dynamic_fan_speed", dynamic_fan_speeds);
    toggle_option("overhangs_fan_speed", ! dynamic_fan_speeds);

    // The auxiliary fan speed needs the auxiliary fan G-code of the printer.
    toggle_option("additional_cooling_fan_speed", printer_config.has("auxiliary_fan_gcode") && ! printer_config.opt_string("auxiliary_fan_gcode").empty());

    bool cooling_preserve_perimeters = cooling && static_cast<CoolingSlowdownLogicType>(config.option("cooling_slowdown_logic")->getInts().at(0)) == CoolingSlowdownLogicType::ConsistentSurface;
    toggle_option("cooling_perimeter_transition_distance", cooling_preserve_perimeters);

    // Advanced
    bool multitool_ramming = config.opt_bool("filament_multitool_ramming", 0);
    toggle_option("filament_multitool_ramming_volume", multitool_ramming);
    toggle_option("filament_multitool_ramming_flow", multitool_ramming);

    // Pressure advance (doc section 46): the value and the adaptive one need pressure advance enabled.
    const bool pressure_advance = config.opt_bool("enable_pressure_advance", 0);
    toggle_option("pressure_advance", pressure_advance);
    toggle_option("adaptive_pressure_advance", pressure_advance);
}

void toggle_printer_fields(const DynamicPrintConfig& config, size_t extruders_count, const ToggleField& toggle)
{
    auto toggle_option = [&toggle](const std::string& opt_key, bool enable, int opt_index = -1) { toggle(opt_key, enable, opt_index); };

    const GCodeFlavor flavor = config.option<ConfigOptionEnum<GCodeFlavor>>("gcode_flavor")->value;
    bool have_multiple_extruders = extruders_count > 1;

    // Custom G-code
    toggle_option("toolchange_gcode", have_multiple_extruders);

    // General
    toggle_option("single_extruder_multi_material", have_multiple_extruders);

    bool is_marlin_flavor = flavor == gcfMarlinLegacy || flavor == gcfMarlinFirmware;
    // Disable silent mode for non-marlin firmwares.
    toggle_option("silent_mode", is_marlin_flavor);

    toggle_option("fan_speedup_overhangs", config.opt_float("fan_speedup_time") > 0);
    // Binary G-code stores the thumbnails in their own blocks.
    toggle_option("thumbnails_end_file", ! config.opt_bool("binary_gcode"));

    // Extruder pages
    for (size_t extruder = 0; extruder < extruders_count; ++extruder) {
        const int i = int(extruder);
        bool have_retract_length = config.opt_float("retract_length", i) > 0;
        const bool ramping_lift = config.opt_bool("travel_ramping_lift", i);
        const bool lifts_z = (ramping_lift && config.opt_float("travel_max_lift", i) > 0)
                          || (! ramping_lift && config.opt_float("retract_lift", i) > 0);

        // when using firmware retraction, firmware decides retraction length
        bool use_firmware_retraction = config.opt_bool("use_firmware_retraction");
        toggle_option("retract_length", !use_firmware_retraction, i);

        toggle_option("retract_lift", ! ramping_lift, i);
        toggle_option("travel_max_lift", ramping_lift, i);
        toggle_option("travel_slope", ramping_lift, i);

        // user can customize travel length if we have retraction length or we"re using
        // firmware retraction
        toggle_option("retract_before_travel", have_retract_length || use_firmware_retraction, i);

        // user can customize other retraction options if retraction is enabled
        bool retraction = (have_retract_length || use_firmware_retraction);

        // retract lift above / below only applies if using retract lift
        for (auto el : { "retract_lift_above", "retract_lift_below" })
            toggle_option(el, lifts_z, i);

        // some options only apply when not using firmware retraction
        for (auto el : { "retract_speed", "deretract_speed", "retract_before_wipe", "retract_restart_extra", "wipe" })
            toggle_option(el, retraction && !use_firmware_retraction, i);

        bool wipe = config.opt_bool("wipe", i);
        toggle_option("retract_before_wipe", wipe, i);

        toggle_option("travel_lift_before_obstacle", ramping_lift, i);

        toggle_option("retract_length_toolchange", have_multiple_extruders, i);

        bool toolchange_retraction = config.opt_float("retract_length_toolchange", i) > 0;
        toggle_option("retract_restart_extra_toolchange", have_multiple_extruders && toolchange_retraction, i);
    }

    // Machine limits
    bool enabled = config.option<ConfigOptionEnum<MachineLimitsUsage>>("machine_limits_usage")->value != MachineLimitsUsage::Ignore;
    bool silent_mode = config.opt_bool("silent_mode");
    int  max_field = silent_mode ? 2 : 1;
    for (const std::string &opt : Preset::machine_limits_options()) {
        const bool option_enabled = (opt == "machine_max_junction_deviation") ? flavor == gcfMarlinFirmware && enabled : enabled;
        if (boost::starts_with(opt, "klipper_")) {
            toggle_option(opt, enabled);
            continue;
        }
        for (int i = 0; i < max_field; ++ i)
            toggle_option(opt, option_enabled, i);
    }
}

// ---- Why a field is greyed out ----

namespace {

// The settings, noting which ones the rules look at.
class WatchedConfig : public DynamicPrintConfig
{
public:
    explicit WatchedConfig(const DynamicPrintConfig& config) : DynamicPrintConfig(config) {}

    const ConfigOption* optptr(const t_config_option_key& opt_key) const override
        { read.insert(opt_key); return DynamicPrintConfig::optptr(opt_key); }
    ConfigOption* optptr(const t_config_option_key& opt_key, bool create = false) override
        { read.insert(opt_key); return DynamicPrintConfig::optptr(opt_key, create); }

    mutable std::set<std::string> read;
};

// All the rules for the fields of one kind of settings.
void run_rules(Preset::Type type, DynamicPrintConfig& config, const ToggleField& toggle)
{
    switch (type) {
    case Preset::TYPE_PRINT:
        ConfigManipulation(nullptr, toggle, nullptr).toggle_print_fff_options(&config, config);
        break;
    case Preset::TYPE_SLA_PRINT:
        ConfigManipulation(nullptr, toggle, nullptr).toggle_print_sla_options(&config);
        break;
    case Preset::TYPE_FILAMENT:
        toggle_filament_fields(config, config, toggle);
        // The fields with a check box in front of them.
        for (const auto& [title, keys] : filament_overrides_option_keys)
            for (const std::string& opt_key : keys)
                toggle(opt_key, filament_override_usable(config, opt_key) && ! config.option(opt_key)->is_nil(), -1);
        toggle("idle_temperature", ! config.option("idle_temperature")->is_nil(), -1);
        break;
    case Preset::TYPE_PRINTER:
        // The SLA printers have no rules.
        if (config.has("nozzle_diameter"))
            toggle_printer_fields(config, config.option<ConfigOptionFloats>("nozzle_diameter")->size(), toggle);
        break;
    default:
        break;
    }
}

bool is_usable(Preset::Type type, DynamicPrintConfig& config, const std::string& opt_key, int opt_index)
{
    bool usable = true;
    run_rules(type, config, [&](const std::string& key, bool enable, int index) {
        if (std::max(index, 0) == opt_index && key == opt_key)
            usable = enable;
    });
    return usable;
}

using Values = std::vector<std::unique_ptr<ConfigOption>>;

// Another value of the same kind. With several values (extruders) all of them. nullptr if there is no such value.
std::unique_ptr<ConfigOption> make_value(const ConfigOption& now, std::string text)
{
    if (now.is_vector() && text != "nil") {
        const std::string one = text;
        for (size_t i = 1; i < static_cast<const ConfigOptionVectorBase&>(now).size(); ++i)
            text += "," + one;
    }
    std::unique_ptr<ConfigOption> value(now.clone());
    return value->deserialize(text) ? std::move(value) : nullptr;
}

std::unique_ptr<ConfigOption> make_number(const ConfigOption& now, double number)
{
    return make_value(now, number == std::round(number) ? std::to_string((long long)(number)) : float_to_string_decimal_point(number));
}

// The other values of a setting that are worth trying.
Values other_values(const std::string& opt_key, const ConfigOption& now)
{
    Values                 out;
    const ConfigOptionDef* def = print_config_def.get(opt_key);
    if (def == nullptr)
        return out;

    auto add = [&out, &now](std::unique_ptr<ConfigOption> value) {
        if (value && ! (*value == now))
            out.emplace_back(std::move(value));
    };
    auto add_numbers = [&add, &now, def](std::initializer_list<double> numbers) {
        for (double number : numbers)
            if (number >= def->min && number <= def->max)
                add(make_number(now, number));
    };

    if (opt_key == "nozzle_diameter") {
        // Only the number of extruders matters.
        const std::vector<double>& diameters = static_cast<const ConfigOptionFloats&>(now).values;
        for (size_t count : { 1, 2 })
            if (count != diameters.size())
                out.emplace_back(new ConfigOptionFloats(count, diameters.empty() ? 0.4 : diameters.front()));
        return out;
    }

    switch (now.type()) {
    case coBool:
    case coBools:
        add(make_value(now, "1"));
        add(make_value(now, "0"));
        break;
    case coInt:
    case coInts:
        add_numbers({ 0., 1., -1. });
        break;
    case coFloat:
    case coFloats:
        add_numbers({ 0., 1. });
        break;
    case coPercent:
    case coPercents:
        add_numbers({ 0., 20., 100. });
        break;
    case coFloatOrPercent:
    case coFloatsOrPercents:
        add_numbers({ 0., 1. });
        break;
    case coString: {
        const bool empty = static_cast<const ConfigOptionString&>(now).value.empty();
        out.emplace_back(new ConfigOptionString(empty ? "x" : ""));
        break;
    }
    case coEnum:
        if (def->enum_def)
            for (size_t i = 0; i < def->enum_def->values().size(); ++i) {
                std::unique_ptr<ConfigOption> value(now.clone());
                value->setInt(def->enum_def->index_to_enum(int(i)));
                add(std::move(value));
            }
        break;
    case coEnums:
        if (def->enum_def)
            for (const std::string& name : def->enum_def->values()) {
                // The values of the presets only read numbers.
                std::string names = name;
                for (size_t i = 1; i < static_cast<const ConfigOptionVectorBase&>(now).size(); ++i)
                    names += "," + name;
                std::unique_ptr<ConfigOption> named(def->create_empty_option());
                if (named->deserialize(names)) {
                    std::unique_ptr<ConfigOption> value(now.clone());
                    value->set(named.get());
                    add(std::move(value));
                }
            }
        break;
    default:
        break;
    }
    if (now.nullable())
        add(make_value(now, "nil"));
    return out;
}

// The settings that decide if a field can be used.
using Dependencies = std::map<std::string, std::set<std::string>>;

// Tries every other value of the settings the rules look at, for the default and for random settings, and notes which fields change.
Dependencies find_dependencies(Preset::Type type)
{
    using States = std::map<std::pair<std::string, int>, bool>;
    auto run = [type](DynamicPrintConfig& config) {
        States states;
        run_rules(type, config, [&states](const std::string& key, bool enable, int index) { states[{ key, std::max(index, 0) }] = enable; });
        return states;
    };

    DynamicPrintConfig defaults;
    if (type == Preset::TYPE_SLA_PRINT)
        defaults.apply(SLAFullPrintConfig::defaults());
    else {
        defaults = DynamicPrintConfig::full_print_config();
        // The settings that override the ones of the printer are only in the filament profiles.
        for (const std::string& key : Preset::filament_options())
            defaults.option(key, true);
    }

    Dependencies out;
    std::mt19937 random(1);
    const int rounds = 60;
    for (int round = 0; round < rounds; ++round) {
        WatchedConfig config(defaults);
        run(config);
        // Twice: with other values the rules look at more settings.
        for (int pass = 0; round > 0 && pass < 2; ++pass) {
            for (const std::string& key : std::set<std::string>(config.read))
                if (ConfigOption* option = config.option(key))
                    if (Values values = other_values(key, *option); ! values.empty())
                        if (size_t i = random() % (values.size() + 1); i < values.size())
                            option->set(values[i].get());
            run(config);
        }
        const States states = run(config);
        for (const std::string& key : std::set<std::string>(config.read)) {
            ConfigOption* option = config.option(key);
            if (option == nullptr)
                continue;
            const std::unique_ptr<ConfigOption> now(option->clone());
            for (const std::unique_ptr<ConfigOption>& value : other_values(key, *now)) {
                option->set(value.get());
                for (const auto& [field, usable] : run(config))
                    if (auto it = states.find(field); it != states.end() && it->second != usable)
                        out[field.first].insert(key);
            }
            option->set(now.get());
        }
    }
    return out;
}

std::shared_future<std::map<Preset::Type, Dependencies>>& all_dependencies()
{
    // Never deleted: the destructor waits for the thread, which is gone already when Windows ends the program.
    static auto& future = *new std::shared_future<std::map<Preset::Type, Dependencies>>(std::async(std::launch::async, []() {
        std::map<Preset::Type, Dependencies> out;
        for (Preset::Type type : { Preset::TYPE_PRINT, Preset::TYPE_FILAMENT, Preset::TYPE_PRINTER, Preset::TYPE_SLA_PRINT })
            out[type] = find_dependencies(type);
        return out;
    }).share());
    return future;
}

Preset::Type type_of_setting(const std::string& opt_key)
{
    auto in = [&opt_key](const std::vector<std::string>& keys) { return std::find(keys.begin(), keys.end(), opt_key) != keys.end(); };
    return in(Preset::print_options())     ? Preset::TYPE_PRINT :
           in(Preset::filament_options())  ? Preset::TYPE_FILAMENT :
           in(Preset::sla_print_options()) ? Preset::TYPE_SLA_PRINT : Preset::TYPE_PRINTER;
}

// ---- The text ----

// The names of settings and values are translated with the ones of the settings tabs.
wxString setting_name(const std::string& opt_key)
{
    // As they are called on their page: "Enable" says nothing without the name of the group.
    static const std::map<std::string, std::string> names {
        { "nozzle_diameter",      L("Extruders") },
        { "wipe_tower",           L("Wipe tower") },
        { "ooze_prevention",      L("Ooze prevention") },
        { "machine_limits_usage", L("How to apply limits") }
    };
    if (auto it = names.find(opt_key); it != names.end())
        return _(from_u8(it->second));
    const ConfigOptionDef* def = print_config_def.get(opt_key);
    const std::string&     label = def->full_label.empty() ? def->label : def->full_label;
    return label.empty() ? from_u8(opt_key) : _(from_u8(label));
}

wxString join(const std::vector<wxString>& words)
{
    wxString out;
    for (size_t i = 0; i < words.size(); ++i)
        out += (i == 0 ? wxString() : i + 1 < words.size() ? wxString(", ") : " " + _L("or") + " ") + words[i];
    return out;
}

// The number in a setting, NaN if there is none.
double get_number(const ConfigOption& option, int index)
{
    auto at = [index](const auto& values) { return values.empty() ? std::nan("") : double(values[size_t(index) < values.size() ? index : 0]); };
    if (option.is_nil())
        return std::nan("");
    switch (option.type()) {
    case coInt:              return static_cast<const ConfigOptionInt&>(option).value;
    case coInts:             return at(static_cast<const ConfigOptionVector<int>&>(option).values);
    case coFloat:
    case coPercent:
    case coFloatOrPercent:   return option.getFloat();
    case coFloats:
    case coPercents:         return at(static_cast<const ConfigOptionVector<double>&>(option).values);
    case coFloatsOrPercents: {
        const auto& values = static_cast<const ConfigOptionVector<FloatOrPercent>&>(option).values;
        return values.empty() ? std::nan("") : values[size_t(index) < values.size() ? index : 0].value;
    }
    default:                 return std::nan("");
    }
}

// How a number has to be. works() tries a value.
wxString number_text(double now, double best, bool whole, const wxString& unit, const ConfigOptionDef& def, const std::function<bool(double)>& works)
{
    auto text = [&unit](double number) { return format_wxstr("%1%", number) + unit; };

    // Where it starts to work, on the way from the value now to one that works.
    double fails = now;
    const double step = whole ? 1. : 1e-6;
    for (int i = 0; i < 60 && std::abs(best - fails) > step * 1.001; ++i) {
        const double middle = whole ? std::floor(0.5 * (best + fails)) : 0.5 * (best + fails);
        (works(middle) ? best : fails) = middle;
    }
    if (! whole) {
        // The round number between the two.
        const double edge = std::round(0.5 * (best + fails) * 1e4) * 1e-4;
        if (! works(edge))
            return format_wxstr(best > now ? _L("above %1%") : _L("below %1%"), text(edge));
        best = edge;
    }
    if (best > now)
        return whole && fails == 0 ? format_wxstr(_L("above %1%"), text(0)) : format_wxstr(_L("at least %1%"), text(best));
    const double less = best - (whole ? 1. : 0.01);
    return less < def.min || ! works(less) ? "= " + text(best) : format_wxstr(_L("at most %1%"), text(best));
}

// "Default acceleration" above 0 (now 0)
// now: the value the user has, working: the other values that enable the field, option: the setting in the settings that are being tried.
wxString need_text(const std::string& opt_key, int index, const ConfigOption& now, const std::vector<const ConfigOption*>& working,
                   ConfigOption& option, const std::function<bool()>& field_usable)
{
    const ConfigOptionDef& def  = *print_config_def.get(opt_key);
    const wxString         name = "\"" + setting_name(opt_key) + "\" ";
    auto                   with_now = [](const wxString& text, const wxString& now_text) { return text + " (" + format_wxstr(_L("now %1%"), now_text) + ")"; };

    if (opt_key == "nozzle_diameter") {
        auto count = [](const ConfigOption& diameters) { return static_cast<const ConfigOptionFloats&>(diameters).size(); };
        const size_t have = count(now), needed = count(*working.front());
        return with_now(name + (needed > have ? format_wxstr(_L("at least %1%"), needed) : "= " + format_wxstr("%1%", needed)), format_wxstr("%1%", have));
    }

    // Not set is only an answer if there is no other one.
    std::vector<const ConfigOption*> values;
    for (const ConfigOption* value : working)
        if (! value->is_nil())
            values.emplace_back(value);
    if (values.empty())
        return name + _L("without its box ticked");

    switch (now.type()) {
    case coBool:
    case coBools: {
        const ConfigOption& value = *values.front();
        const bool          on    = value.type() == coBool ? value.getBool() : static_cast<const ConfigOptionVector<unsigned char>&>(value).values.front() != 0;
        return name + (on ? _L("on") : _L("off"));
    }
    case coString:
        return static_cast<const ConfigOptionString*>(values.front())->value.empty() ?
            with_now(name + _L("empty"), _L("filled in")) : with_now(name + _L("filled in"), _L("empty"));
    case coEnum:
    case coEnums: {
        auto label = [&def, index](const ConfigOption& value) {
            int number = 0;
            if (value.type() == coEnum)
                number = value.getInt();
            else if (const std::vector<int> numbers = value.getInts(); ! numbers.empty())
                number = numbers[size_t(index) < numbers.size() ? index : 0];
            const auto text = def.enum_def->enum_to_label(number);
            return text ? _(from_u8(text->get())) : wxString("?");
        };
        // Everything but the value it has now.
        if (values.size() > 2 && values.size() + 1 == def.enum_def->values().size())
            return name + format_wxstr(_L("other than %1%"), label(now));
        std::vector<wxString> labels;
        for (const ConfigOption* value : values)
            labels.emplace_back(label(*value));
        return with_now(name + "= " + join(labels), label(now));
    }
    default: {
        const bool     whole = now.type() == coInt || now.type() == coInts;
        const double   have  = get_number(now, index);
        const bool     percent = now.type() == coPercent || now.type() == coPercents ||
            (now.type() == coFloatOrPercent && static_cast<const ConfigOptionFloatOrPercent&>(now).percent);
        const wxString unit = percent ? "%" : "";
        if (std::isnan(have))
            return name + _L("set");
        // The nearest of the values that work.
        double best = get_number(*values.front(), index);
        for (const ConfigOption* value : values)
            if (const double number = get_number(*value, index); std::abs(number - have) < std::abs(best - have))
                best = number;
        auto works = [&option, &field_usable](double number) {
            const std::unique_ptr<ConfigOption> value = make_number(option, number);
            if (! value)
                return false;
            const std::unique_ptr<ConfigOption> old(option.clone());
            option.set(value.get());
            const bool usable = field_usable();
            option.set(old.get());
            return usable;
        };
        return with_now(name + number_text(have, best, whole, unit, def, works), format_wxstr("%1%", have) + unit);
    }
    }
}

} // namespace

wxString GreyedOutReason::text() const
{
    const wxString or_ = " " + _L("or") + " ", and_ = ",\n" + _L("and") + " ";
    auto add = [](wxString& text, const wxString& separator, const wxString& more) { text += (text.empty() ? wxString() : separator) + more; };

    // A need of all the ways is said once: "A or B, and C" instead of "A, and C, or B, and C".
    auto needed_everywhere = [this](const Need& need) {
        return ways.size() > 1 && std::all_of(ways.begin(), ways.end(), [&need](const std::vector<Need>& way) {
            return std::any_of(way.begin(), way.end(), [&need](const Need& other) { return other.text == need.text; }); });
    };
    wxString everywhere, one_of;
    bool     one_left = true;   // in every way
    for (const std::vector<Need>& way : ways) {
        size_t left = 0;
        for (const Need& need : way)
            if (! needed_everywhere(need)) {
                add(one_of, or_, need.text);
                ++left;
            } else if (&way == &ways.front())
                add(everywhere, and_, need.text);
        one_left &= left == 1;
    }
    if (one_left && ! everywhere.empty())
        // The one a click goes to comes first.
        return needed_everywhere(ways.front().front()) ? everywhere + and_ + one_of : one_of + and_ + everywhere;

    wxString out;
    for (const std::vector<Need>& way : ways) {
        wxString all;
        for (const Need& need : way)
            add(all, and_, need.text);
        add(out, ",\n" + _L("or") + " ", all);
    }
    return out;
}

void prepare_greyed_out_reasons()
{
    all_dependencies();
}

GreyedOutReason find_greyed_out_reason(Preset::Type type, const DynamicPrintConfig& settings, const std::string& opt_key, int opt_index)
{
    GreyedOutReason    out;
    DynamicPrintConfig config = settings;
    auto field_usable = [&]() { return is_usable(type, config, opt_key, opt_index); };
    if (field_usable())
        return out;

    // The settings it depends on, with the values to try.
    struct Setting
    {
        std::string                   key;
        ConfigOption*                 option;   // in config
        std::unique_ptr<ConfigOption> now;
        Values                        others;
    };
    std::vector<Setting> list;
    const std::map<Preset::Type, Dependencies>& all = all_dependencies().get();
    if (auto fields = all.find(type); fields != all.end())
        if (auto keys = fields->second.find(opt_key); keys != fields->second.end())
            for (const std::string& key : keys->second)
                if (ConfigOption* option = config.option(key))
                    if (Values others = other_values(key, *option); ! others.empty())
                        list.push_back({ key, option, std::unique_ptr<ConfigOption>(option->clone()), std::move(others) });

    std::vector<size_t> picked;
    // Looks for values of the picked settings that enable the field. They stay set if there are any.
    std::function<bool(size_t)> find_values = [&](size_t i) {
        if (i == picked.size())
            return field_usable();
        Setting& setting = list[picked[i]];
        for (const std::unique_ptr<ConfigOption>& value : setting.others) {
            setting.option->set(value.get());
            if (find_values(i + 1))
                return true;
        }
        setting.option->set(setting.now.get());
        return false;
    };
    auto add_way = [&]() {
        std::vector<GreyedOutReason::Need> way;
        for (size_t i : picked) {
            // All the values that work together with the ones of the other settings.
            Setting&                            setting = list[i];
            const std::unique_ptr<ConfigOption> found(setting.option->clone());
            std::vector<const ConfigOption*>    working;
            for (const std::unique_ptr<ConfigOption>& value : setting.others) {
                setting.option->set(value.get());
                if (field_usable())
                    working.emplace_back(value.get());
            }
            setting.option->set(found.get());
            GreyedOutReason::Need need;
            need.opt_key   = setting.key;
            need.opt_index = opt_index;
            need.type      = type_of_setting(setting.key);
            // The check box in front of the field.
            need.text      = setting.key == opt_key ? _L("the box in front of it ticked") :
                                                      need_text(setting.key, opt_index, *setting.now, working, *setting.option, field_usable);
            way.emplace_back(std::move(need));
        }
        for (size_t i : picked)
            list[i].option->set(list[i].now.get());
        // The settings that can't be used either come last, and the box in front of the field itself.
        auto rank = [&](const GreyedOutReason::Need& need) { return need.opt_key == opt_key ? 2 : is_usable(need.type, config, need.opt_key, opt_index) ? 0 : 1; };
        std::stable_sort(way.begin(), way.end(), [&](const GreyedOutReason::Need& l, const GreyedOutReason::Need& r) { return rank(l) < rank(r); });
        out.ways.emplace_back(std::move(way));
    };
    // First one setting alone, then two and three together.
    std::function<void(size_t, size_t)> pick = [&](size_t from, size_t count) {
        if (count == 0) {
            if (find_values(0))
                add_way();
            return;
        }
        for (size_t i = from; i + count <= list.size(); ++i) {
            picked.emplace_back(i);
            pick(i + 1, count - 1);
            picked.pop_back();
        }
    };
    for (size_t count = 1; count <= 3 && out.empty(); ++count)
        pick(0, count);

    // Switches first. Nobody prints a vase to use some other setting.
    auto rank = [](const std::vector<GreyedOutReason::Need>& way) {
        const std::string& key = way.front().opt_key;
        if (key == "spiral_vase")
            return 9;
        switch (print_config_def.get(key)->type) {
        case coBool:
        case coBools: return 0;
        case coEnum:
        case coEnums: return 1;
        default:      return 2;
        }
    };
    std::stable_sort(out.ways.begin(), out.ways.end(), [&rank](const auto& l, const auto& r) { return rank(l) < rank(r); });
    return out;
}

// ---- In the settings tabs ----

DynamicPrintConfig edited_settings()
{
    const PresetBundle& presets = *wxGetApp().preset_bundle;
    const bool          fff     = presets.printers.get_edited_preset().printer_technology() == ptFFF;
    DynamicPrintConfig  config  = (fff ? presets.prints : presets.sla_prints).get_edited_preset().config;
    config.apply((fff ? presets.filaments : presets.sla_materials).get_edited_preset().config, true);
    config.apply(presets.printers.get_edited_preset().config, true);
    return config;
}

GreyedOutHint greyed_out_hint(Preset::Type type, const DynamicPrintConfig& config, const std::string& opt_id)
{
    const size_t          hash      = opt_id.find('#');
    const int             opt_index = hash == std::string::npos ? 0 : atoi(opt_id.c_str() + hash + 1);
    const std::string     opt_key   = opt_id.substr(0, hash);
    const GreyedOutReason reason    = find_greyed_out_reason(type, config, opt_key, opt_index);
    GreyedOutHint         hint;
    if (reason.empty())
        return hint;
    hint.text = format_wxstr(_L("Greyed out: needs %1%."), reason.text());

    const GreyedOutReason::Need& need = reason.ways.front().front();
    if (need.opt_key == opt_key)
        return hint;    // the box in front of it

    // The page of the setting, and its name there: with the number of the extruder or without.
    std::string              target = need.opt_key + "#" + std::to_string(need.opt_index);
    Search::GroupAndCategory place;
    if (need.opt_key == "nozzle_diameter") {
        target = "extruders_count";
        place  = { "Capabilities", "General" };
    } else if (! wxGetApp().searcher().find_group_and_category(target, need.type, place)) {
        target = need.opt_key;
        if (! wxGetApp().searcher().find_group_and_category(target, need.type, place))
            return hint;
    }
    wxString path = Tab::translate_category(place.category, need.type);
    if (! place.group.IsEmpty() && _(place.group) != path)
        path += " > " + _(place.group);
    Tab* tab = wxGetApp().get_tab(need.type);
    if (need.type != type)
        path = tab->title() + " > " + path;
    // Not shown in the mode the user picked.
    if (const ConfigOptionMode mode = print_config_def.get(need.opt_key)->mode; mode > wxGetApp().get_mode()) {
        hint.text += "\n" + path + ", " + (mode == comExpert ? _L("Expert mode") : _L("Normal mode"));
        return hint;
    }
    hint.text += "\n" + format_wxstr(_L("Click the field to go there: %1%"), path);
    hint.opt_id = target;
    hint.go     = [tab, target, category = place.category]() { tab->activate_option(target, category); };
    return hint;
}

}} // namespace Slic3r::GUI
