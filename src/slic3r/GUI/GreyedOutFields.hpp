#ifndef slic3r_GreyedOutFields_hpp_
#define slic3r_GreyedOutFields_hpp_

// Fork: which fields of the settings are greyed out, and why.
//
// The rules only need the settings, not the GUI. The tabs enable and disable their fields by them, and the reason why a field is
// greyed out is found by trying the same rules with changed settings. So there is no second list to keep up to date with the
// rules: a new rule explains itself.

#include <functional>
#include <string>
#include <utility>
#include <vector>

#include <wx/string.h>

#include "libslic3r/Preset.hpp"

namespace Slic3r {

class DynamicPrintConfig;

namespace GUI {

// The setting, if it can be used, and which value of it (extruder, normal / stealth mode of the machine limits), -1: it has only one.
using ToggleField = std::function<void(const std::string& opt_key, bool enable, int opt_index)>;

// The rules of the filament and the printer settings. Those of the print settings: ConfigManipulation::toggle_print_fff_options().
void toggle_filament_fields(const DynamicPrintConfig& config, const DynamicPrintConfig& printer_config, const ToggleField& toggle);
void toggle_printer_fields(const DynamicPrintConfig& config, size_t extruders_count, const ToggleField& toggle);

// The filament settings that override the ones of the printer, by group.
extern const std::vector<std::pair<std::string, std::vector<std::string>>> filament_overrides_option_keys;
// Can the check box in front of an override be used? The field behind it also needs the box to be ticked.
bool filament_override_usable(const DynamicPrintConfig& config, const std::string& opt_key);

// What a greyed out field needs.
struct GreyedOutReason
{
    // A setting to change, and how.
    struct Need
    {
        std::string  opt_key;
        int          opt_index { 0 };
        Preset::Type type { Preset::TYPE_INVALID };
        wxString     text;  // "Default acceleration" above 0 (now 0)
    };
    // One of these is enough, all the needs of it have to be met. The best one to start with is the first need of the first one.
    std::vector<std::vector<Need>> ways;

    bool     empty() const { return ways.empty(); }
    wxString text() const;
};

// config: the print, filament and printer settings together. Empty when no rule greys out the field.
GreyedOutReason find_greyed_out_reason(Preset::Type type, const DynamicPrintConfig& config, const std::string& opt_key, int opt_index = 0);

// Which settings a field depends on is found once, by trying the rules with random settings. This takes a moment (0.5 s): started
// in the background, so that the first tooltip doesn't have to wait for it.
void prepare_greyed_out_reasons();

// For the tooltip of a greyed out field, and what a click on it does (may be empty).
struct GreyedOutHint
{
    wxString              text;
    std::string           opt_id;   // of the setting it goes to
    std::function<void()> go;
};
// opt_id: the setting as the field has it, "retract_length#1".
GreyedOutHint greyed_out_hint(Preset::Type type, const DynamicPrintConfig& config, const std::string& opt_id);
// The settings selected in the tabs, with the changes not saved yet.
DynamicPrintConfig edited_settings();

} // namespace GUI
} // namespace Slic3r

#endif // slic3r_GreyedOutFields_hpp_
