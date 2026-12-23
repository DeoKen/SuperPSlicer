#ifndef slic3r_GUI_CopySettingsDialog_hpp_
#define slic3r_GUI_CopySettingsDialog_hpp_

#include <functional>
#include <map>
#include <set>
#include <string>
#include <vector>

#include "GUI_Utils.hpp"
#include "libslic3r/Preset.hpp"

class wxButton;
class wxCheckBox;
class wxCheckListBox;
class wxDataViewListCtrl;
class wxRadioButton;
class wxStaticText;
class wxTextCtrl;
class ComboBox;

namespace Slic3r { namespace GUI {

// Copies ticked settings of one profile to all the ticked profiles (doc section 51, libslic3r/PresetCopy).
class CopySettingsDialog : public DPIDialog
{
public:
    CopySettingsDialog(wxWindow *parent);

protected:
    void on_dpi_changed(const wxRect &suggested_rect) override;

private:
    struct Setting
    {
        std::string key;
        wxString    label;
        wxString    page;
        wxString    value;
        // Values in the compared profiles, with the names of the profiles.
        std::vector<std::pair<wxString, std::vector<std::string>>> others;
        bool        differs { false };
    };

    std::vector<Preset::Type> m_types;
    std::vector<std::string>  m_sources;
    std::vector<std::string>  m_targets;
    // All the settings of the source, and the ones shown in the list.
    std::vector<Setting>      m_settings;
    std::vector<size_t>       m_shown;
    std::set<std::string>     m_ticked;
    bool                      m_filling { false };

    ::ComboBox         *m_type;
    ::ComboBox         *m_source;
    wxCheckListBox     *m_target_list;
    wxButton           *m_same_type;
    wxTextCtrl         *m_find;
    wxCheckBox         *m_only_different;
    wxDataViewListCtrl *m_list;
    wxTextCtrl         *m_details;
    wxPanel            *m_pa_panel;
    wxRadioButton      *m_pa_replace;
    wxRadioButton      *m_pa_add;
    wxStaticText       *m_status;

    Preset::Type              type() const;
    PresetCollection&         presets() const;
    // The profile as shown in the settings tabs, with its unsaved changes.
    const Preset*             source() const;
    std::vector<std::string>  ticked_targets() const;

    void type_changed();
    void source_changed();
    // Compares the source with the ticked profiles (none ticked: with all of them).
    void compare();
    void fill_list();
    void show_details();
    void update_status();
    void tick_targets(const std::function<bool(const Preset &)> &tick);
    // Asks to save or discard the unsaved changes of a target, false to cancel.
    bool resolve_unsaved_changes(const std::vector<std::string> &targets);
    void copy();
};

} } // namespace Slic3r::GUI

#endif // slic3r_GUI_CopySettingsDialog_hpp_
