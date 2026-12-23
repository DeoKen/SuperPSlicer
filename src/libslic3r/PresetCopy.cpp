#include "PresetCopy.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <ctime>
#include <set>

#include <boost/algorithm/string/predicate.hpp>
#include <boost/filesystem.hpp>
#include <boost/nowide/fstream.hpp>

#include "PresetBundle.hpp"
#include "Utils.hpp"

namespace Slic3r {

static const std::string PA_MODEL_KEY = "adaptive_pressure_advance_model";

bool preset_copy_never(const std::string &key)
{
    return key == "inherits" || boost::ends_with(key, "_settings_id") || key == "printer_model" || key == "printer_variant" ||
           key == "printer_vendor" || key == "printer_technology" || key == "filament_vendor";
}

bool preset_copy_by_hand(const std::string &key)
{
    return boost::starts_with(key, "compatible_");
}

namespace {

struct PASection
{
    // "; nozzle 0.4", empty for the lines before the first header (any nozzle).
    std::string              header;
    std::vector<std::string> lines;

    bool has_measurements() const;
};

// The acceleration and flow of a line "PA,flow,acceleration", false for notes and OrcaSlicer's placeholder "0,0,0".
bool measurement(const std::string &line, double &acceleration, double &flow)
{
    double pa;
    return ! line.empty() && line.front() != ';' && sscanf(line.c_str(), "%lf , %lf , %lf", &pa, &flow, &acceleration) == 3 &&
           (pa != 0. || flow != 0. || acceleration != 0.);
}

bool PASection::has_measurements() const
{
    double a, f;
    return std::any_of(lines.begin(), lines.end(), [&a, &f](const std::string &l) { return measurement(l, a, f); });
}

std::vector<PASection> split_sections(const std::string &model)
{
    std::vector<PASection> out(1);
    size_t start = 0;
    while (start < model.size()) {
        size_t eol = model.find('\n', start);
        if (eol == std::string::npos)
            eol = model.size();
        std::string line = model.substr(start, eol - start);
        start = eol + 1;
        while (! line.empty() && (line.back() == '\r' || line.back() == ' '))
            line.pop_back();
        if (boost::starts_with(line, "; nozzle "))
            out.push_back({ line, {} });
        else if (! line.empty())
            out.back().lines.emplace_back(std::move(line));
    }
    return out;
}

// The lines of source, and the ones of target with an acceleration source doesn't have.
std::vector<std::string> merge_accelerations(const std::vector<std::string> &target, const std::vector<std::string> &source)
{
    struct Line { double acceleration, flow; std::string text; };
    std::vector<std::string> notes;
    std::vector<Line>        lines;
    std::vector<double>      accelerations;
    double                   a, f;
    for (const std::string &l : source)
        if (measurement(l, a, f)) {
            lines.push_back({ a, f, l });
            accelerations.emplace_back(a);
        } else
            notes.emplace_back(l);
    for (const std::string &l : target)
        if (measurement(l, a, f)) {
            if (std::none_of(accelerations.begin(), accelerations.end(), [a](double s) { return std::abs(s - a) < 0.5; }))
                lines.push_back({ a, f, l });
        } else if (l.front() == ';' && std::find(notes.begin(), notes.end(), l) == notes.end())
            notes.emplace_back(l);
    std::stable_sort(lines.begin(), lines.end(), [](const Line &l, const Line &r) {
        return l.acceleration < r.acceleration || (l.acceleration == r.acceleration && l.flow < r.flow); });
    for (Line &l : lines)
        notes.emplace_back(std::move(l.text));
    return notes;
}

} // namespace

std::string adaptive_pa_model_copy(const std::string &target, const std::string &source, bool keep_accelerations)
{
    std::vector<PASection> out     = split_sections(target);
    bool                   changed = false;
    for (PASection &src : split_sections(source)) {
        if (! src.has_measurements())
            continue;
        changed = true;
        auto it = std::find_if(out.begin(), out.end(), [&src](const PASection &s) { return s.header == src.header; });
        if (it == out.end())
            out.emplace_back(std::move(src));
        else
            it->lines = keep_accelerations ? merge_accelerations(it->lines, src.lines) : src.lines;
    }
    if (! changed)
        return target;
    std::string text;
    for (const PASection &s : out) {
        if (! s.header.empty())
            text += s.header + "\n";
        // OrcaSlicer's placeholder before the first nozzle is of no use beside measurements, notes stay.
        const bool placeholder = s.header.empty() && ! s.has_measurements();
        for (const std::string &l : s.lines)
            if (! placeholder || l.front() == ';')
                text += l + "\n";
    }
    return text;
}

// Copies the profiles of folder to <data dir>/profile-backup-<date>/<folder name>, returns the backup folder.
static boost::filesystem::path backup_presets(const boost::filesystem::path &folder)
{
    namespace fs = boost::filesystem;
    const std::time_t now = std::time(nullptr);
    char              date[32];
    std::strftime(date, sizeof(date), "%Y-%m-%d_%H%M%S", std::localtime(&now));
    const fs::path base   = fs::path(data_dir()) / (std::string("profile-backup-") + date);
    fs::path       backup = base;
    for (int i = 2; fs::exists(backup); ++ i)
        backup = base.string() + "_" + std::to_string(i);
    fs::create_directories(backup / folder.filename());
    for (const fs::directory_entry &entry : fs::directory_iterator(folder))
        if (fs::is_regular_file(entry.status()) && boost::iends_with(entry.path().filename().string(), ".ini"))
            fs::copy_file(entry.path(), backup / folder.filename() / entry.path().filename());
    return backup;
}

PresetCopyResult copy_settings_to_presets(PresetCollection &presets, const DynamicPrintConfig &source, const std::vector<std::string> &targets,
                                          const std::vector<std::string> &keys, bool keep_accelerations)
{
    PresetCopyResult result;
    const auto       fail = [&result](const std::string &error) { result.error = error; return result; };

    for (const std::string &key : keys)
        if (preset_copy_never(key) || ! source.has(key))
            return fail("The setting \"" + key + "\" can't be copied.");

    // Everything is checked and computed before the first change.
    std::vector<std::pair<Preset*, DynamicPrintConfig>> changes;
    for (const std::string &name : std::set<std::string>(targets.begin(), targets.end())) {
        // The saved profile, not the edited copy.
        Preset *preset = presets.find_preset(name, false, false);
        if (preset == nullptr)
            return fail("There is no profile \"" + name + "\".");
        if (! preset->is_user() || preset->is_external)
            return fail("The profile \"" + name + "\" can't be changed.");
        if (name == presets.get_selected_preset_name() && presets.current_is_dirty())
            return fail("The profile \"" + name + "\" has unsaved changes.");
        DynamicPrintConfig config = preset->config;
        for (const std::string &key : keys) {
            const ConfigOption *from = source.option(key);
            const auto         *to   = key == PA_MODEL_KEY ? config.option<ConfigOptionStrings>(key) : nullptr;
            if (to == nullptr || to->values.empty()) {
                config.set_key_value(key, from->clone());
                continue;
            }
            auto       *model  = static_cast<ConfigOptionStrings*>(to->clone());
            const auto *source_model = static_cast<const ConfigOptionStrings*>(from);
            if (! source_model->values.empty())
                for (size_t i = 0; i < model->values.size(); ++ i)
                    model->values[i] = adaptive_pa_model_copy(model->values[i], source_model->get_at(i), keep_accelerations);
            config.set_key_value(key, model);
        }
        if (preset->type == Preset::TYPE_PRINTER && preset->printer_technology() == ptFFF)
            // The settings per extruder of a printer with another number of extruders.
            if (const auto *nozzles = preset->config.option<ConfigOptionFloats>("nozzle_diameter"); nozzles != nullptr)
                config.set_num_extruders((unsigned int)nozzles->values.size());
        const bool changed = std::any_of(keys.begin(), keys.end(), [&config, preset](const std::string &key) {
            const ConfigOption *old = preset->config.option(key);
            return old == nullptr || *old != *config.option(key);
        });
        if (changed)
            changes.emplace_back(preset, std::move(config));
    }
    if (changes.empty())
        return result;

    for (const auto &[preset, config] : changes) {
        boost::nowide::ofstream file(preset->file, std::ios::app);
        if (! file.good())
            return fail("The file \"" + preset->file + "\" can't be written.");
    }
    try {
        result.backup = backup_presets(boost::filesystem::path(changes.front().first->file).parent_path()).string();
    } catch (const std::exception &ex) {
        return fail(std::string("The backup of the profiles failed: ") + ex.what());
    }

    for (auto &[preset, config] : changes) {
        preset->config = std::move(config);
        if (preset->type == Preset::TYPE_PRINTER)
            copy_bed_model_and_texture_if_needed(preset->config);
        preset->save();
        result.changed.emplace_back(preset->name);
        if (preset->name == presets.get_selected_preset_name())
            // Had no unsaved changes: the edited copy is the new profile.
            presets.discard_current_changes();
    }
    return result;
}

} // namespace Slic3r
