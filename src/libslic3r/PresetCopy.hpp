// Copies settings of one profile to many profiles (doc section 51), without GUI. The window is GUI/CopySettingsDialog.
#ifndef slic3r_PresetCopy_hpp_
#define slic3r_PresetCopy_hpp_

#include <string>
#include <vector>

#include "Preset.hpp"

namespace Slic3r {

// What makes a profile that profile (its parent, its name, the printer model): never copied.
bool preset_copy_never(const std::string &key);
// Which printers / print profiles a profile is for: only copied when ticked one by one.
bool preset_copy_by_hand(const std::string &key);

// The adaptive pressure advance measurements (adaptive_pressure_advance_model) of target after copying the ones of source.
// The nozzles source has no measurements for stay as they are. For the others target gets the measurements of source;
// with keep_accelerations it also keeps its own accelerations that source doesn't have.
std::string adaptive_pa_model_copy(const std::string &target, const std::string &source, bool keep_accelerations);

struct PresetCopyResult
{
    // Names of the profiles written.
    std::vector<std::string> changed;
    // Folder with the profiles as they were, empty if nothing was written.
    std::string              backup;
    // Not empty: nothing was changed.
    std::string              error;
};

// Copies keys from source (the settings of a profile, maybe with unsaved changes) to the user profiles named targets, in memory
// and in their files. The folder of the profiles is copied to <data dir>/profile-backup-<date> first. A target selected in the
// settings tabs must not have unsaved changes; its edited copy is updated too. The number of extruders of a printer stays.
PresetCopyResult copy_settings_to_presets(PresetCollection &presets, const DynamicPrintConfig &source, const std::vector<std::string> &targets,
                                          const std::vector<std::string> &keys, bool keep_accelerations);

} // namespace Slic3r

#endif // slic3r_PresetCopy_hpp_
