///|/ Copyright (c) Prusa Research 2019 - 2023 Oleksandra Iushchenko @YuSanka, Enrico Turri @enricoturri1966, Lukáš Matěna @lukasmatena, Lukáš Hejl @hejllukas
///|/
///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
///|/
#ifndef slic3r_GLGizmoSeam_hpp_
#define slic3r_GLGizmoSeam_hpp_

#include "GLGizmoPainterBase.hpp"

#include "slic3r/GUI/I18N.hpp"
#include "libslic3r/WallLines.hpp"

namespace Slic3r::GUI {

class GLGizmoSeam : public GLGizmoPainterBase
{
public:
    GLGizmoSeam(GLCanvas3D& parent, const std::string& icon_filename, unsigned int sprite_id)
        : GLGizmoPainterBase(parent, icon_filename, sprite_id) {}

    void render_painter_gizmo() override;
    // Fork, Line tool: the mouse events go to it, else to the brush (GLGizmoPainterBase).
    bool gizmo_event(SLAGizmoEventType action, const Vec2d &mouse_position, bool shift_down, bool alt_down, bool control_down) override;

protected:
    void on_render_input_window(float x, float y, float bottom_limit) override;
    std::string on_get_name() const override;
    PainterGizmoType get_painter_type() const override;

    wxString handle_snapshot_action_name(bool shift_down, Button button_down) const override;

    std::string get_gizmo_entering_text() const override { return _u8L("Entering Seam painting"); }
    std::string get_gizmo_leaving_text() const override { return _u8L("Leaving Seam painting"); }
    std::string get_action_snapshot_name() const override { return _u8L("Paint-on seam editing"); }

private:
    bool on_init() override;

    void update_model_object() const override;
    void update_from_model_object() override;

    void on_opening() override {}
    void on_shutdown() override;

    // Fork, Line tool: a left click enforces the highlighted line up the wall under the cursor (the corner near it, else
    // straight up and down through it), a right click blocks the highlighted wall between two corners (its flat side if the
    // corners are rounded, a band of it on a round part), Shift + left click removes the painted line or area under the cursor.
    void update_hover(const Vec2d &mouse_position);
    void clear_hover();
    void render_hover();
    void block_hovered();
    bool remove_hovered();
    // The facets of the wall, rounded corner or flat side under the cursor, empty for a band.
    const std::vector<int>& hovered_facets() const { return m_hover.whole_wall ? m_wall.facets : m_hover.side; }
    // The mesh of a model part prepared for finding its lines, made when needed.
    const WallLines& wall_lines(int mesh_idx);

    // Half the width of a painted line (mm).
    static constexpr float LineRadius = 0.2f;
    bool  m_line_tool{ true };
    float m_corner_angle{ 30.f };
    // At most this much of the height (mm), centered on the cursor; 0 = the whole line.
    float m_max_height{ 0.f };
    // Width of the band blocked on a wall without corners (mm).
    float m_block_width{ 5.f };

    struct Hover
    {
        // The model part under the cursor, -1 = none, the facet and the point (world coordinates).
        int              mesh_idx{ -1 };
        int              facet{ -1 };
        Vec3d            point{ Vec3d::Zero() };
        WallLines::Line  line;
        // What a right click blocks: the wall m_wall, else the rounded corner or flat side, else the band.
        bool             whole_wall{ false };
        std::vector<int> side;
        WallLines::Strip strip;
    };
    Hover             m_hover;
    GLModel           m_hover_line_model;
    GLModel           m_hover_area_model;
    // It shows m_wall.
    bool              m_area_is_wall{ false };
    // How far from the cursor a corner is taken (mm).
    double            m_snap_distance{ 1. };
    // The wall under the cursor, kept while the cursor stays on it.
    WallLines::Wall   m_wall;
    std::vector<char> m_in_wall;
    int               m_wall_mesh_idx{ -1 };
    bool              m_clicked{ false };
    // The tool's window on the canvas (min, max): the part below it is not painted.
    Vec2d             m_window_min{ Vec2d::Zero() };
    Vec2d             m_window_max{ Vec2d::Zero() };

    struct PreparedMesh
    {
        std::vector<double>        key;
        std::unique_ptr<WallLines> lines;
    };
    std::vector<PreparedMesh> m_prepared;

    // This map holds all translated description texts, so they can be easily referenced during layout calculations
    // etc. When language changes, GUI is recreated and this class constructed again, so the change takes effect.
    std::map<std::string, std::string> m_desc;
};



} // namespace Slic3r::GUI


#endif // slic3r_GLGizmoSeam_hpp_
