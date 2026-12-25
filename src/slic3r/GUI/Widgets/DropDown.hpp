#ifndef slic3r_GUI_DropDown_hpp_
#define slic3r_GUI_DropDown_hpp_

#include <wx/stattext.h>
#include <wx/popupwin.h>

#include <boost/date_time/posix_time/posix_time.hpp>

#include "../wxExtensions.hpp"
#include "StateHandler.hpp"

#define DD_NO_CHECK_ICON    0x0001
#define DD_NO_DROP_ICON     0x0002
#define DD_NO_TEXT          0x0004
#define DD_STYLE_MASK       0x0008

wxDECLARE_EVENT(EVT_DISMISS, wxCommandEvent);

// Fork: headings between the items of a list. A heading has a row of its own, but it is no item: the indices of the items
// stay the same, and it can't be pointed at or selected.
class DropDownHeadings
{
public:
    void clear() { m_headings.clear(); }
    // Added in the order of the list.
    void add(int before_item, const wxString& text) { m_headings.push_back({ before_item, text }); }

    int  row_count(int item_count) const { return item_count + int(m_headings.size()); }
    int  row_of_item(int item) const {
        int row = item;
        for (const Heading& heading : m_headings)
            if (heading.before_item <= item)
                ++row;
        return row;
    }
    // -1 for a heading and outside of the list.
    int  item_of_row(int row, int item_count) const {
        if (row < 0 || row >= row_count(item_count) || text_of_row(row) != nullptr)
            return -1;
        int item = row;
        for (size_t i = 0; i < m_headings.size(); ++i)
            if (m_headings[i].before_item + int(i) < row)
                --item;
        return item;
    }
    // nullptr for an item.
    const wxString* text_of_row(int row) const {
        for (size_t i = 0; i < m_headings.size(); ++i)
            if (m_headings[i].before_item + int(i) == row)
                return &m_headings[i].text;
        return nullptr;
    }

private:
    struct Heading { int before_item; wxString text; };
    std::vector<Heading> m_headings;
};

class DropDown : public wxPopupTransientWindow
{
    std::vector<wxString> &       texts;
    std::vector<wxBitmapBundle> & icons;
    DropDownHeadings              headings;
    bool                          need_sync  = false;
    int                         selection = -1;
    int                         hover_item = -1;

    double radius;
    bool   use_content_width = false;
    bool   align_icon        = false;
    bool   text_off          = false;

    wxSize textSize;
    wxSize iconSize;
    wxSize rowSize;

    StateHandler state_handler;
    StateColor   text_color;
    StateColor   border_color;
    StateColor   selector_border_color;
    StateColor   selector_background_color;
    ScalableBitmap check_bitmap;

    bool pressedDown = false;
    bool slider_grabbed = false;
    boost::posix_time::ptime dismissTime;
    wxPoint                  offset; // x not used
    wxPoint                  dragStart;

public:
    DropDown(std::vector<wxString> &texts,
             std::vector<wxBitmapBundle> &icons);
    
    DropDown(wxWindow *     parent,
             std::vector<wxString> &texts,
             std::vector<wxBitmapBundle> &icons,
             long           style     = 0);
    
    void Create(wxWindow *     parent,
             long           style     = 0);
    
    void Invalidate(bool clear = false);

    int GetSelection() const { return selection; }

    void SetSelection(int n);

    wxString GetValue() const;
    void     SetValue(const wxString &value);

    void SetCornerRadius(double radius);

    void SetBorderColor(StateColor const & color);

    void SetSelectorBorderColor(StateColor const & color);

    void SetTextColor(StateColor const &color);

    void SetSelectorBackgroundColor(StateColor const &color);

    void SetUseContentWidth(bool use);

    void SetAlignIcon(bool align);

    // Fork: a heading above the item with this index, see DropDownHeadings.
    void AddHeading(int before_item, const wxString& text);
    void ClearHeadings();

    void Rescale();

    bool HasDismissLongTime();

    static void SetTransparentBG(wxDC& dc, wxWindow* win);

    void CallDismissAndNotify() { DismissAndNotify(); }
    
protected:
    void OnDismiss() override;

private:
    void paintEvent(wxPaintEvent& evt);
    void paintNow();

    void render(wxDC& dc);
    void renderHeading(wxDC& dc, const wxRect& row, const wxString& text);

    // Rows of the list: the items and the headings.
    int  row_count() const { return headings.row_count(int(texts.size())); }

    friend class ComboBox;
    void messureSize();
    void autoPosition();

    // some useful events
    void mouseDown(wxMouseEvent& event);
    void mouseReleased(wxMouseEvent &event);
    void mouseCaptureLost(wxMouseCaptureLostEvent &event);
    void mouseMove(wxMouseEvent &event);
    void mouseWheelMoved(wxMouseEvent &event);

    void sendDropDownEvent();


    DECLARE_EVENT_TABLE()
};

#endif // !slic3r_GUI_DropDown_hpp_
