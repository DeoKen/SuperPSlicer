#include "CopySettingsDialog.hpp"

#include <algorithm>

#include <boost/filesystem/path.hpp>

#include <wx/button.h>
#include <wx/checkbox.h>
#include <wx/checklst.h>
#include <wx/dataview.h>
#include <wx/panel.h>
#include <wx/radiobut.h>
#include <wx/sizer.h>
#include <wx/stattext.h>
#include <wx/textctrl.h>

#include "libslic3r/PresetBundle.hpp"
#include "libslic3r/PresetCopy.hpp"

#include "ExtraRenderers.hpp"
#include "GUI.hpp"
#include "GUI_App.hpp"
#include "I18N.hpp"
#include "MainFrame.hpp"
#include "MsgDialog.hpp"
#include "Plater.hpp"
#include "Search.hpp"
#include "Sidebar.hpp"
#include "Tab.hpp"
#include "UnsavedChangesDialog.hpp"
#include "Widgets/ComboBox.hpp"
#include "format.hpp"

namespace Slic3r { namespace GUI {

static const char *PA_MODEL_KEY = "adaptive_pressure_advance_model";

// The value of a setting, all the values of a vector.
static wxString value_text(const std::string &key, const DynamicPrintConfig &config)
{
    const ConfigOption *opt = config.option(key);
    if (opt == nullptr)
        return _L("(not saved: default)");
    size_t count = 1;
    // These are shown whole by get_string_value().
    if (opt->is_vector() && key != "compatible_printers" && key != "compatible_prints" && key != "gcode_substitutions" && key != "bed_shape")
        count = static_cast<const ConfigOptionVectorBase*>(opt)->size();
    if (count == 0)
        return _L("(empty)");
    wxString out;
    for (size_t i = 0; i < count; ++ i)
        out += (i == 0 ? "" : ", ") + get_string_value(count == 1 ? key : key + "#" + std::to_string(i), config);
    return out.IsEmpty() ? _L("(empty)") : out;
}

// One line for the list.
static wxString shorten(wxString text)
{
    text.Replace("\r", "");
    text.Replace("\n", " | ");
    return text.length() > 80 ? text.Left(77) + "..." : text;
}

static std::string filament_type(const Preset &preset)
{
    const auto *opt = preset.config.option<ConfigOptionStrings>("filament_type");
    return opt == nullptr || opt->values.empty() ? std::string() : opt->values.front();
}

CopySettingsDialog::CopySettingsDialog(wxWindow *parent)
    : DPIDialog(parent, wxID_ANY, _L("Copy settings to profiles"), wxDefaultPosition, wxDefaultSize, wxDEFAULT_DIALOG_STYLE | wxRESIZE_BORDER)
{
    SetFont(wxGetApp().normal_font());
    const int em = em_unit();

    const auto label  = [this](const wxString &text) { return new wxStaticText(this, wxID_ANY, text); };
    const auto button = [this](const wxString &text, std::function<void()> action) {
        auto *btn = new wxButton(this, wxID_ANY, text, wxDefaultPosition, wxDefaultSize, wxBU_EXACTFIT);
        btn->Bind(wxEVT_BUTTON, [action](wxCommandEvent &) { action(); });
        return btn;
    };

    const bool    fff = wxGetApp().preset_bundle->printers.get_edited_preset().printer_technology() == ptFFF;
    wxArrayString type_names;
    if (fff) {
        m_types = { Preset::TYPE_PRINT, Preset::TYPE_FILAMENT, Preset::TYPE_PRINTER };
        type_names.Add(_L("Print settings"));
        type_names.Add(_L("Filaments"));
    } else {
        m_types = { Preset::TYPE_SLA_PRINT, Preset::TYPE_SLA_MATERIAL, Preset::TYPE_PRINTER };
        type_names.Add(_L("Print settings"));
        type_names.Add(_L("Materials"));
    }
    type_names.Add(_L("Printers"));

    // The app's own combo boxes: wxChoice stays white in the dark mode.
    m_type   = new ::ComboBox(this, wxID_ANY, wxEmptyString, wxDefaultPosition, wxSize(16 * em, -1), 0, nullptr, wxCB_READONLY | DD_NO_CHECK_ICON);
    for (const wxString &name : type_names)
        m_type->Append(name);
    m_source = new ::ComboBox(this, wxID_ANY, wxEmptyString, wxDefaultPosition, wxSize(38 * em, -1), 0, nullptr, wxCB_READONLY | DD_NO_CHECK_ICON);
    auto *top = new wxBoxSizer(wxHORIZONTAL);
    top->Add(label(_L("Profiles:")), 0, wxALIGN_CENTER_VERTICAL | wxRIGHT, em / 2);
    top->Add(m_type, 0, wxALIGN_CENTER_VERTICAL | wxRIGHT, 2 * em);
    top->Add(label(_L("Copy from:")), 0, wxALIGN_CENTER_VERTICAL | wxRIGHT, em / 2);
    top->Add(m_source, 0, wxALIGN_CENTER_VERTICAL);

    // Left: the profiles to change.
    auto *left         = new wxBoxSizer(wxVERTICAL);
    auto *left_buttons = new wxBoxSizer(wxHORIZONTAL);
    left_buttons->Add(label(_L("To:")), 1, wxALIGN_CENTER_VERTICAL);
    left_buttons->Add(button(_L("All"), [this]() { tick_targets([](const Preset &) { return true; }); }), 0, wxRIGHT, em / 2);
    m_same_type = button(_L("Same type"), [this]() {
        if (const Preset *src = source(); src != nullptr)
            tick_targets([type = filament_type(*src)](const Preset &preset) { return filament_type(preset) == type; });
    });
    m_same_type->SetToolTip(_L("Tick the filaments of the same type (PLA, ABS...) as the one to copy from."));
    left_buttons->Add(m_same_type, 0, wxRIGHT, em / 2);
    left_buttons->Add(button(_L("None"), [this]() { tick_targets([](const Preset &) { return false; }); }));
    m_target_list = new wxCheckListBox(this, wxID_ANY, wxDefaultPosition, wxSize(32 * em, 40 * em));
    left->Add(left_buttons, 0, wxEXPAND | wxBOTTOM, em / 2);
    left->Add(m_target_list, 1, wxEXPAND);

    // Right: the settings.
    auto *right         = new wxBoxSizer(wxVERTICAL);
    auto *right_buttons = new wxBoxSizer(wxHORIZONTAL);
    m_find           = new wxTextCtrl(this, wxID_ANY, wxEmptyString, wxDefaultPosition, wxSize(22 * em, -1));
    m_only_different = new wxCheckBox(this, wxID_ANY, _L("Only the ones that differ"));
    m_only_different->SetValue(true);
    right_buttons->Add(label(_L("Settings, find:")), 0, wxALIGN_CENTER_VERTICAL | wxRIGHT, em / 2);
    right_buttons->Add(m_find, 0, wxALIGN_CENTER_VERTICAL | wxRIGHT, em);
    right_buttons->Add(m_only_different, 0, wxALIGN_CENTER_VERTICAL);
    right_buttons->AddStretchSpacer();
    auto *tick_shown = button(_L("Tick shown"), [this]() {
        for (size_t i : m_shown)
            if (! preset_copy_by_hand(m_settings[i].key))
                m_ticked.insert(m_settings[i].key);
        fill_list();
    });
    tick_shown->SetToolTip(_L("Tick all the settings in the list, except which printers and print profiles a profile is compatible with: tick these one by one."));
    right_buttons->Add(tick_shown, 0, wxRIGHT, em / 2);
    right_buttons->Add(button(_L("Untick all"), [this]() { m_ticked.clear(); fill_list(); }));

    m_list = new wxDataViewListCtrl(this, wxID_ANY, wxDefaultPosition, wxSize(108 * em, 36 * em), wxDV_SINGLE | wxDV_ROW_LINES
#ifdef _WIN32
        | wxBORDER_SIMPLE
#endif
    );
    m_list->AppendToggleColumn("", wxDATAVIEW_CELL_ACTIVATABLE, 3 * em, wxALIGN_CENTER, 0);
    // The app's text renderer: the text of the selected row stays readable in the dark mode.
    const auto add_column = [this](const wxString &title, int width) {
        m_list->AppendColumn(new wxDataViewColumn(title, new TextRenderer(), m_list->GetColumnCount(), width, wxALIGN_LEFT, wxDATAVIEW_COL_RESIZABLE), "string");
    };
    add_column(_L("Setting"), 26 * em);
    add_column(_L("Page"), 28 * em);
    add_column(_L("Copy this value"), 18 * em);
    add_column(_L("Now in the other profiles"), 32 * em);
    m_details = new wxTextCtrl(this, wxID_ANY, wxEmptyString, wxDefaultPosition, wxSize(-1, 8 * em), wxTE_MULTILINE | wxTE_READONLY | wxBORDER_SIMPLE);

    m_pa_panel   = new wxPanel(this);
    m_pa_panel->SetFont(GetFont());
    m_pa_replace = new wxRadioButton(m_pa_panel, wxID_ANY, _L("Replace their measurements"), wxDefaultPosition, wxDefaultSize, wxRB_GROUP);
    m_pa_add     = new wxRadioButton(m_pa_panel, wxID_ANY, _L("Add: also keep their other accelerations"));
    m_pa_replace->SetValue(true);
    const wxString pa_tooltip = _L("For the nozzle diameters the copied profile has measurements for. The measurements for other nozzles stay.");
    m_pa_replace->SetToolTip(pa_tooltip);
    m_pa_add->SetToolTip(pa_tooltip);
    auto *pa_sizer = new wxBoxSizer(wxHORIZONTAL);
    pa_sizer->Add(new wxStaticText(m_pa_panel, wxID_ANY, _L("Adaptive pressure advance:")), 0, wxALIGN_CENTER_VERTICAL | wxRIGHT, em);
    pa_sizer->Add(m_pa_replace, 0, wxALIGN_CENTER_VERTICAL | wxRIGHT, em);
    pa_sizer->Add(m_pa_add, 0, wxALIGN_CENTER_VERTICAL);
    m_pa_panel->SetSizer(pa_sizer);

    right->Add(right_buttons, 0, wxEXPAND | wxBOTTOM, em / 2);
    right->Add(m_list, 1, wxEXPAND);
    right->Add(m_details, 0, wxEXPAND | wxTOP, em / 2);
    right->Add(m_pa_panel, 0, wxEXPAND | wxTOP, em / 2);

    auto *middle = new wxBoxSizer(wxHORIZONTAL);
    middle->Add(left, 0, wxEXPAND | wxRIGHT, em);
    middle->Add(right, 1, wxEXPAND);

    m_status = label(wxEmptyString);
    auto *copy_button  = button(_L("Copy") + dots, [this]() { copy(); });
    auto *close_button = new wxButton(this, wxID_CANCEL, _L("Close"));
    copy_button->Bind(wxEVT_UPDATE_UI, [this](wxUpdateUIEvent &evt) { evt.Enable(! m_ticked.empty() && ! ticked_targets().empty()); });
    auto *bottom = new wxBoxSizer(wxHORIZONTAL);
    bottom->Add(m_status, 1, wxALIGN_CENTER_VERTICAL);
    bottom->Add(copy_button, 0, wxEXPAND | wxLEFT, em);
    bottom->Add(close_button, 0, wxLEFT, em / 2);

    auto *sizer = new wxBoxSizer(wxVERTICAL);
    sizer->Add(top, 0, wxEXPAND | wxALL, em);
    sizer->Add(middle, 1, wxEXPAND | wxLEFT | wxRIGHT, em);
    sizer->Add(bottom, 0, wxEXPAND | wxALL, em);

    m_type->Bind(wxEVT_COMBOBOX, [this](wxCommandEvent &) { type_changed(); });
    m_source->Bind(wxEVT_COMBOBOX, [this](wxCommandEvent &) { source_changed(); });
    m_target_list->Bind(wxEVT_CHECKLISTBOX, [this](wxCommandEvent &) { compare(); });
    m_find->Bind(wxEVT_TEXT, [this](wxCommandEvent &) { fill_list(); });
    m_only_different->Bind(wxEVT_CHECKBOX, [this](wxCommandEvent &) { fill_list(); });
    m_list->Bind(wxEVT_DATAVIEW_SELECTION_CHANGED, [this](wxDataViewEvent &) { show_details(); });
    m_list->Bind(wxEVT_DATAVIEW_ITEM_VALUE_CHANGED, [this](wxDataViewEvent &evt) {
        const int row = m_list->ItemToRow(evt.GetItem());
        if (m_filling || evt.GetColumn() != 0 || row < 0 || size_t(row) >= m_shown.size())
            return;
        const std::string &key = m_settings[m_shown[row]].key;
        if (m_list->GetToggleValue(row, 0))
            m_ticked.insert(key);
        else
            m_ticked.erase(key);
        update_status();
    });

    wxGetApp().UpdateDlgDarkUI(this);
    wxGetApp().UpdateDVCDarkUI(m_list);

    // The profiles of the settings tab shown.
    int selected = 0;
    if (const auto *tab = dynamic_cast<const Tab*>(wxGetApp().tab_panel()->GetCurrentPage()); tab != nullptr)
        if (auto it = std::find(m_types.begin(), m_types.end(), tab->type()); it != m_types.end())
            selected = int(it - m_types.begin());
    m_type->SetSelection(selected);
    type_changed();

    SetSizer(sizer);
    sizer->SetSizeHints(this);
    CenterOnParent();
}

void CopySettingsDialog::on_dpi_changed(const wxRect &)
{
    GetSizer()->SetSizeHints(this);
    Refresh();
}

Preset::Type CopySettingsDialog::type() const { return m_types[std::max(0, m_type->GetSelection())]; }

PresetCollection& CopySettingsDialog::presets() const { return wxGetApp().preset_bundle->get_presets(type()); }

const Preset* CopySettingsDialog::source() const
{
    const int i = m_source->GetSelection();
    return i < 0 || size_t(i) >= m_sources.size() ? nullptr : presets().find_preset(m_sources[i], false, true);
}

std::vector<std::string> CopySettingsDialog::ticked_targets() const
{
    std::vector<std::string> out;
    for (size_t i = 0; i < m_targets.size(); ++ i)
        if (m_target_list->IsChecked((unsigned int)i))
            out.emplace_back(m_targets[i]);
    return out;
}

void CopySettingsDialog::type_changed()
{
    const PresetCollection  &collection = presets();
    const PrinterTechnology  technology = wxGetApp().preset_bundle->printers.get_edited_preset().printer_technology();
    m_sources.clear();
    m_source->Clear();
    m_targets.clear();
    m_target_list->Clear();
    m_ticked.clear();
    int selected = 0;
    for (const Preset &saved : collection()) {
        if (saved.is_default || ! saved.is_visible || (type() == Preset::TYPE_PRINTER && saved.printer_technology() != technology))
            continue;
        const bool active = saved.name == collection.get_selected_preset_name();
        if (active)
            selected = int(m_sources.size());
        m_sources.emplace_back(saved.name);
        m_source->Append(from_u8(saved.name) + (active && collection.current_is_dirty() ? " " + _L("(modified)") : wxString()));
    }
    m_same_type->Show(type() == Preset::TYPE_FILAMENT);
    if (! m_sources.empty())
        m_source->SetSelection(selected);
    Layout();
    source_changed();
}

void CopySettingsDialog::source_changed()
{
    const std::vector<std::string> ticked = ticked_targets();
    const Preset                  *src    = source();
    m_targets.clear();
    m_target_list->Clear();
    if (src != nullptr)
        for (const std::string &name : m_sources) {
            const Preset *preset = presets().find_preset(name, false, false);
            if (name == src->name || preset == nullptr || ! preset->is_user() || preset->is_external)
                continue;
            m_targets.emplace_back(name);
            const int i = m_target_list->Append(from_u8(name));
            m_target_list->Check(i, std::find(ticked.begin(), ticked.end(), name) != ticked.end());
        }
    // The colors of the new items.
    wxGetApp().UpdateDarkUI(m_target_list);
    compare();
}

void CopySettingsDialog::tick_targets(const std::function<bool(const Preset &)> &tick)
{
    for (size_t i = 0; i < m_targets.size(); ++ i) {
        const Preset *preset = presets().find_preset(m_targets[i], false, true);
        m_target_list->Check((unsigned int)i, preset != nullptr && tick(*preset));
    }
    compare();
}

void CopySettingsDialog::compare()
{
    m_settings.clear();
    const Preset *src = source();
    if (src == nullptr) {
        fill_list();
        return;
    }
    std::vector<std::string> names = ticked_targets();
    m_list->GetColumn(4)->SetTitle(names.empty() ? _L("Now in the other profiles") : _L("Now in the ticked profiles"));
    if (names.empty())
        names = m_targets;
    std::vector<const Preset*> others;
    for (const std::string &name : names)
        if (const Preset *preset = presets().find_preset(name, false, true); preset != nullptr)
            others.emplace_back(preset);

    const Search::OptionsSearcher &searcher = wxGetApp().searcher();
    for (const std::string &key : src->config.keys()) {
        const ConfigOptionDef *def = src->config.option_def(key);
        if (def == nullptr || preset_copy_never(key))
            continue;
        Setting setting;
        setting.key   = key;
        setting.label = _(from_u8(def->full_label.empty() ? def->label : def->full_label));
        if (setting.label.IsEmpty())
            setting.label = from_u8(key);
        Search::GroupAndCategory place;
        if (searcher.find_group_and_category(key, type(), place)) {
            // With the group: "Infill" is a width in one group and a speed in another.
            setting.page = Tab::translate_category(place.category, type());
            if (! place.group.IsEmpty() && place.group != place.category)
                setting.page += " > " + _(place.group);
        } else
            setting.page = _(from_u8(def->category));
        setting.value = value_text(key, src->config);
        const ConfigOption *opt = src->config.option(key);
        for (const Preset *preset : others) {
            const ConfigOption *other = preset->config.option(key);
            if (other == nullptr || *other != *opt)
                setting.differs = true;
            const wxString text = value_text(key, preset->config);
            auto it = std::find_if(setting.others.begin(), setting.others.end(), [&text](const auto &v) { return v.first == text; });
            if (it == setting.others.end())
                it = setting.others.insert(setting.others.end(), { text, {} });
            it->second.emplace_back(preset->name);
        }
        m_settings.emplace_back(std::move(setting));
    }
    std::sort(m_settings.begin(), m_settings.end(), [](const Setting &a, const Setting &b) {
        const int page = a.page.CmpNoCase(b.page);
        const int name = a.label.CmpNoCase(b.label);
        return page != 0 ? page < 0 : name != 0 ? name < 0 : a.key < b.key; });
    // Settings the new source doesn't have.
    for (auto it = m_ticked.begin(); it != m_ticked.end();)
        it = src->config.has(*it) ? std::next(it) : m_ticked.erase(it);
    fill_list();
}

void CopySettingsDialog::fill_list()
{
    const wxString find = m_find->GetValue().Strip(wxString::both).Lower();
    m_filling = true;
    m_list->Freeze();
    m_list->DeleteAllItems();
    m_shown.clear();
    for (size_t i = 0; i < m_settings.size(); ++ i) {
        const Setting &setting = m_settings[i];
        const bool     ticked  = m_ticked.count(setting.key) > 0;
        if (m_only_different->GetValue() && ! setting.differs && ! ticked)
            continue;
        if (! find.IsEmpty() && ! (setting.label + "\n" + setting.page + "\n" + from_u8(setting.key)).Lower().Contains(find))
            continue;
        wxString now;
        if (setting.differs)
            for (const auto &[text, names] : setting.others)
                now += (now.IsEmpty() ? "" : "  /  ") + shorten(text);
        else
            now = _L("same");
        wxVector<wxVariant> row;
        row.push_back(wxVariant(ticked));
        row.push_back(wxVariant(setting.label));
        row.push_back(wxVariant(setting.page));
        row.push_back(wxVariant(shorten(setting.value)));
        row.push_back(wxVariant(now));
        m_list->AppendItem(row);
        m_shown.emplace_back(i);
    }
    m_list->Thaw();
    m_filling = false;
    show_details();
    update_status();
}

void CopySettingsDialog::show_details()
{
    const int row = m_list->GetSelectedRow();
    if (row < 0 || size_t(row) >= m_shown.size()) {
        m_details->ChangeValue(_L("Select a setting to see its values in each profile."));
        return;
    }
    const Setting &setting = m_settings[m_shown[row]];
    const Preset  *src     = source();
    wxString       text    = setting.label + " (" + from_u8(setting.key) + ")\n" + (src == nullptr ? wxString() : from_u8(src->name)) + ": " + setting.value;
    for (const auto &[value, names] : setting.others) {
        text += "\n";
        for (size_t i = 0; i < names.size(); ++ i)
            text += (i == 0 ? "" : ", ") + from_u8(names[i]);
        text += ": " + value;
    }
    m_details->ChangeValue(text);
}

void CopySettingsDialog::update_status()
{
    m_status->SetLabel(format_wxstr(_L("%1% setting(s) ticked, %2% profile(s) ticked."), m_ticked.size(), ticked_targets().size()));
    const bool pa = m_ticked.count(PA_MODEL_KEY) > 0;
    if (pa != m_pa_panel->IsShown()) {
        m_pa_panel->Show(pa);
        Layout();
    }
}

bool CopySettingsDialog::resolve_unsaved_changes(const std::vector<std::string> &targets)
{
    PresetCollection &collection = presets();
    const std::string name       = collection.get_selected_preset_name();
    if (! collection.current_is_dirty() || std::find(targets.begin(), targets.end(), name) == targets.end())
        return true;
    RichMessageDialog dlg(this, format_wxstr(_L("The profile \"%1%\" has unsaved changes. Save or discard them before copying settings to it?"), name),
                          _L("Copy settings to profiles"), wxYES_NO | wxCANCEL | wxICON_WARNING);
    dlg.SetYesNoCancelLabels(_L("Save"), _L("Discard"), _L("Cancel"));
    const int answer = dlg.ShowModal();
    Tab      *tab    = wxGetApp().get_tab(type());
    if (tab == nullptr || (answer != wxID_YES && answer != wxID_NO))
        return false;
    if (answer == wxID_YES)
        tab->save_preset(name);
    else {
        collection.discard_current_changes();
        tab->load_current_preset();
    }
    return ! collection.current_is_dirty();
}

void CopySettingsDialog::copy()
{
    const std::vector<std::string> targets = ticked_targets();
    const std::vector<std::string> keys(m_ticked.begin(), m_ticked.end());
    if (source() == nullptr || targets.empty() || keys.empty() || ! resolve_unsaved_changes(targets))
        return;

    const bool keep_accelerations = m_pa_add->GetValue();
    wxString   text = format_wxstr(_L("Copy from \"%1%\":"), source()->name) + "\n";
    size_t     count = 0;
    for (const Setting &setting : m_settings)
        if (m_ticked.count(setting.key) > 0 && ++ count <= 20)
            text += "  " + setting.label + (setting.page.IsEmpty() ? wxString() : " (" + setting.page + ")") + " = " + (setting.key == PA_MODEL_KEY ?
                (keep_accelerations ? _L("add the measurements") : _L("replace the measurements")) : shorten(setting.value)) + "\n";
    if (count > 20)
        text += "  " + format_wxstr(_L("... and %1% more"), count - 20) + "\n";
    text += "\n" + format_wxstr(_L("to %1% profile(s):"), targets.size()) + "\n";
    for (const std::string &name : targets)
        text += "  " + from_u8(name) + "\n";
    text += "\n" + _L("The profiles are saved. A backup of the profiles as they are now is made first.");
    if (MessageDialog(this, text, _L("Copy settings to profiles"), wxOK | wxCANCEL | wxICON_QUESTION).ShowModal() != wxID_OK)
        return;

    PresetBundle          &bundle     = *wxGetApp().preset_bundle;
    PresetCollection      &collection = presets();
    const PresetCopyResult result     = copy_settings_to_presets(collection, source()->config, targets, keys, keep_accelerations);
    if (! result.error.empty()) {
        show_error(this, _L("Nothing was changed.") + "\n" + from_u8(result.error));
        return;
    }
    if (result.changed.empty()) {
        show_info(this, _L("Nothing to change: the profiles already have these values."), _L("Copy settings to profiles"));
        return;
    }

    // As after saving a profile (Tab::save_preset()): compatibility, the settings tabs, the lists of profiles, the plater.
    bundle.update_compatible(PresetSelectCompatibleType::Never);
    if (Tab *tab = wxGetApp().get_tab(type()); tab != nullptr) {
        if (std::find(result.changed.begin(), result.changed.end(), collection.get_selected_preset_name()) != result.changed.end())
            tab->load_current_preset();
        else
            tab->update_tab_ui();
    }
    for (Preset::Type t : m_types) {
        if (t != type())
            if (Tab *tab = wxGetApp().get_tab(t); tab != nullptr)
                tab->update_tab_ui();
        wxGetApp().sidebar().update_presets(t);
    }
    wxGetApp().mainframe->diff_dialog.update_presets(type());
    wxGetApp().plater()->on_config_change(bundle.full_config());

    m_ticked.clear();
    compare();
    m_status->SetLabel(format_wxstr(_L("Changed %1% profile(s). Backup: %2%"), result.changed.size(), boost::filesystem::path(result.backup).filename().string()));
}

} } // namespace Slic3r::GUI
