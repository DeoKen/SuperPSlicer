///|/ Copyright (c) Prusa Research 2020 - 2022 Enrico Turri @enricoturri1966, Lukáš Matěna @lukasmatena, Lukáš Hejl @hejllukas, Oleksandra Iushchenko @YuSanka, Vojtěch Bubník @bubnikv
///|/
///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
///|/
#include "GLGizmoSeam.hpp"

#include "libslic3r/Model.hpp"

//#include "slic3r/GUI/3DScene.hpp"
#include "slic3r/GUI/GLCanvas3D.hpp"
#include "slic3r/GUI/GUI_App.hpp"
#include "slic3r/GUI/ImGuiWrapper.hpp"
#include "slic3r/GUI/Plater.hpp"
#include "slic3r/GUI/GUI_ObjectList.hpp"
#include "slic3r/GUI/CameraUtils.hpp"
#include "slic3r/GUI/GLShader.hpp"
#include "slic3r/GUI/MeshUtils.hpp"
#include "slic3r/GUI/OpenGLManager.hpp"
#include "slic3r/Utils/UndoRedo.hpp"

#include <GL/glew.h>


namespace Slic3r::GUI {



void GLGizmoSeam::on_shutdown()
{
    clear_hover();
    m_prepared.clear();
    m_parent.toggle_model_objects_visibility(true);
}

// Transformation of every model part of the selected object to the world coordinates.
static std::vector<Transform3d> part_trafos(const ModelObject &mo, int instance_idx)
{
    std::vector<Transform3d> out;
    const Transform3d        instance = mo.instances[instance_idx < 0 ? 0 : instance_idx]->get_transformation().get_matrix();
    for (const ModelVolume *mv : mo.volumes)
        if (mv->is_model_part())
            out.emplace_back(instance * mv->get_matrix());
    return out;
}

const WallLines& GLGizmoSeam::wall_lines(int mesh_idx)
{
    const ModelObject *mo    = m_c->selection_info()->model_object();
    const Transform3d  trafo = part_trafos(*mo, m_parent.get_selection().get_instance_idx())[mesh_idx];
    const ModelVolume *part  = nullptr;
    int                idx   = -1;
    for (const ModelVolume *mv : mo->volumes)
        if (mv->is_model_part() && ++ idx == mesh_idx)
            part = mv;
    // Prepared again when the part, its mesh or its placement changed.
    std::vector<double> key{ double(part->id().id), double(part->mesh().its.vertices.size()), double(part->mesh().its.indices.size()) };
    key.insert(key.end(), trafo.data(), trafo.data() + 16);
    if (m_prepared.size() <= size_t(mesh_idx))
        m_prepared.resize(mesh_idx + 1);
    PreparedMesh &prepared = m_prepared[mesh_idx];
    if (prepared.lines == nullptr || prepared.key != key) {
        wxBusyCursor wait;
        prepared.lines = std::make_unique<WallLines>(part->mesh().its, trafo);
        prepared.key   = std::move(key);
        m_wall_mesh_idx = -1;
    }
    return *prepared.lines;
}

void GLGizmoSeam::clear_hover()
{
    m_hover         = {};
    m_wall          = {};
    m_wall_mesh_idx = -1;
    m_in_wall.clear();
    m_hover_line_model.reset();
    m_hover_area_model.reset();
}

void GLGizmoSeam::update_hover(const Vec2d &mouse_position)
{
    const bool had_line = ! m_hover.line.empty();
    m_hover = {};
    m_hover_line_model.reset();

    const ModelObject *mo = m_c->selection_info()->model_object();
    if (mo == nullptr || m_triangle_selectors.empty())
        return;

    // The point of the object under the cursor.
    const Camera                           &camera     = wxGetApp().plater()->get_camera();
    const std::vector<Transform3d>          trafos     = part_trafos(*mo, m_parent.get_selection().get_instance_idx());
    const std::vector<const MeshRaycaster*> raycasters = m_c->raycaster()->raycasters();
    double                                  nearest    = std::numeric_limits<double>::max();
    for (size_t i = 0; i < std::min({ trafos.size(), raycasters.size(), m_triangle_selectors.size() }); ++ i) {
        Vec3f  hit, normal;
        size_t facet = 0;
        if (! raycasters[i]->unproject_on_mesh(mouse_position, trafos[i], camera, hit, normal, m_c->object_clipper()->get_clipping_plane(), &facet, false))
            continue;
        const Vec3d point = trafos[i] * hit.cast<double>();
        if (m_c->object_clipper()->get_position() != 0. && m_c->object_clipper()->get_clipping_plane()->is_point_clipped(point))
            continue;
        if (const double d = (camera.get_position() - point).squaredNorm(); d < nearest) {
            nearest          = d;
            m_hover.mesh_idx = int(i);
            m_hover.facet    = int(facet);
            m_hover.point    = point;
        }
    }
    if (m_hover.mesh_idx < 0) {
        m_hover_area_model.reset();
        if (had_line)
            m_parent.set_as_dirty();
        return;
    }

    const WallLines &lines = wall_lines(m_hover.mesh_idx);
    // A corner within 12 pixels of the cursor.
    m_snap_distance = std::clamp(12. / camera.get_zoom(), 0.05, 5.);
    // A rounded or chamfered corner or the end of a thin wall: its middle, once zoomed in the corners of its chamfers,
    // or along it through the cursor.
    std::optional<WallLines::Rounding> rounding = lines.rounding(m_hover.facet, m_hover.point, m_snap_distance, m_corner_angle);
    const WallLines::Line straight = clip_line_height(lines.straight_line(m_hover.facet, m_hover.point), m_hover.point.z(), m_max_height);
    const bool small_rounding = rounding && rounding->width <= 2. * m_snap_distance;
    if (! small_rounding)
        m_hover.line = lines.corner_line(m_hover.facet, m_hover.point, m_snap_distance, m_corner_angle);
    if (m_hover.line.empty() && rounding) {
        if (small_rounding || rounding->distance <= m_snap_distance)
            m_hover.line = rounding->middle;
        else if (rounding->hit)
            m_hover.line = rounding->through;
    }
    m_hover.line = clip_line_height(m_hover.line, m_hover.point.z(), m_max_height);
    if (m_hover.line.empty())
        m_hover.line = straight;

    // The wall, found again only when the cursor left it.
    const bool same_wall = m_wall_mesh_idx == m_hover.mesh_idx && m_in_wall[m_hover.facet];
    if (! same_wall) {
        m_wall          = lines.wall(m_hover.facet, m_corner_angle);
        m_wall_mesh_idx = m_hover.mesh_idx;
        m_in_wall.assign(mo->volumes.empty() ? 0 : m_c->raycaster()->raycasters()[m_hover.mesh_idx]->get_aabb_mesh().get_triangle_mesh()->indices.size(), 0);
        for (int f : m_wall.facets)
            m_in_wall[f] = 1;
    }
    const bool on_rounding = rounding && rounding->hit;
    m_hover.whole_wall = ! on_rounding && ! m_wall.facets.empty() && ! m_wall.closed;
    if (on_rounding)
        m_hover.side = std::move(rounding->facets);
    else if (! m_hover.whole_wall)
        m_hover.side = lines.flat_side(m_hover.facet, m_hover.point, m_block_width);
    if (hovered_facets().empty() && ! straight.empty())
        m_hover.strip = lines.strip(m_hover.facet, m_hover.point, m_block_width, straight.front().point.z(), straight.back().point.z());

    if (! m_hover.whole_wall || ! same_wall || ! m_area_is_wall || ! m_hover_area_model.is_initialized()) {
        m_area_is_wall = m_hover.whole_wall;
        m_hover_area_model.reset();
        const indexed_triangle_set area = hovered_facets().empty() ? lines.strip_mesh(m_hover.strip) : lines.facets_mesh(hovered_facets());
        if (! area.indices.empty())
            m_hover_area_model.init_from(area);
    }
    m_parent.set_as_dirty();
}

void GLGizmoSeam::block_hovered()
{
    TriangleSelectorGUI &selector = *m_triangle_selectors[m_hover.mesh_idx];
    if (! hovered_facets().empty()) {
        // The enforced lines on it stay.
        for (int f : hovered_facets())
            selector.remap_facet(f, { { TriangleStateType::NONE, TriangleStateType::BLOCKER } });
        selector.garbage_collect();
    } else
        wall_lines(m_hover.mesh_idx).paint_strip(selector, m_hover.strip, TriangleStateType::BLOCKER);
    selector.request_update_render_data();
}

bool GLGizmoSeam::remove_hovered()
{
    TriangleSelectorGUI &selector = *m_triangle_selectors[m_hover.mesh_idx];
    const Transform3d    trafo    = part_trafos(*m_c->selection_info()->model_object(), m_parent.get_selection().get_instance_idx())[m_hover.mesh_idx];
    // A line first: it is thin, the blocked wall next to it is nearer to the cursor most of the time.
    std::optional<TriangleSelector::PaintedPiece> piece = selector.nearest_painted_piece(m_hover.point, trafo, TriangleStateType::ENFORCER, m_snap_distance);
    if (! piece) {
        piece = selector.nearest_painted_piece(m_hover.point, trafo, TriangleStateType::BLOCKER, m_snap_distance);
        if (! piece)
            return false;
        if (const std::vector<int> &facets = hovered_facets(); std::find(facets.begin(), facets.end(), piece->facet) != facets.end()) {
            for (int f : facets)
                selector.remap_facet(f, { { TriangleStateType::BLOCKER, TriangleStateType::NONE } });
            selector.garbage_collect();
            selector.request_update_render_data();
            return true;
        }
    }
    // Everything painted the same connected to it, also around corners (90 degrees = any angle).
    selector.bucket_fill_select_triangles(piece->center, piece->facet, TriangleSelector::ClippingPlane(), 90.f, 0.f,
                                          TriangleSelector::BucketFillPropagate::YES, TriangleSelector::ForceReselection::YES);
    selector.seed_fill_apply_on_triangles(TriangleStateType::NONE);
    selector.seed_fill_unselect_all_triangles();
    selector.request_update_render_data();
    return true;
}

bool GLGizmoSeam::gizmo_event(SLAGizmoEventType action, const Vec2d &mouse_position, bool shift_down, bool alt_down, bool control_down)
{
    if (! m_line_tool)
        return GLGizmoPainterBase::gizmo_event(action, mouse_position, shift_down, alt_down, control_down);

    const bool in_window = (mouse_position.array() >= m_window_min.array()).all() && (mouse_position.array() < m_window_max.array()).all();
    switch (action) {
    case SLAGizmoEventType::Moving:
        if (! in_window)
            update_hover(mouse_position);
        else if (m_hover.mesh_idx >= 0) {
            clear_hover();
            m_parent.set_as_dirty();
        }
        return false;
    case SLAGizmoEventType::LeftDown:
    case SLAGizmoEventType::RightDown: {
        if (in_window) {
            m_clicked = true;
            return true;
        }
        update_hover(mouse_position);
        if (m_hover.mesh_idx < 0)
            return false;
        // The click is on the object: no scene rotation or panning, also when there is nothing to paint.
        m_clicked = true;
        const bool left    = action == SLAGizmoEventType::LeftDown;
        bool       painted = false;
        if (left && shift_down)
            painted = remove_hovered();
        else if (left) {
            painted = m_hover.line.size() > 1;
            if (painted) {
                wall_lines(m_hover.mesh_idx).paint_line(*m_triangle_selectors[m_hover.mesh_idx], m_hover.line, LineRadius, TriangleStateType::ENFORCER);
                m_triangle_selectors[m_hover.mesh_idx]->request_update_render_data();
            }
        } else {
            painted = ! hovered_facets().empty() || ! m_hover.strip.facets.empty();
            if (painted)
                block_hovered();
        }
        if (painted) {
            Plater::TakeSnapshot snapshot(wxGetApp().plater(), handle_snapshot_action_name(shift_down, left ? Button::Left : Button::Right),
                                          UndoRedo::SnapshotType::GizmoAction);
            update_model_object();
        }
        m_parent.set_as_dirty();
        return true;
    }
    case SLAGizmoEventType::Dragging:
        return m_clicked;
    case SLAGizmoEventType::LeftUp:
    case SLAGizmoEventType::RightUp: {
        const bool clicked = m_clicked;
        m_clicked = false;
        return clicked;
    }
    default:
        return GLGizmoPainterBase::gizmo_event(action, mouse_position, shift_down, alt_down, control_down);
    }
}

void GLGizmoSeam::render_hover()
{
    const Camera &camera = wxGetApp().plater()->get_camera();
    // What a right click blocks, a light tint over the surface.
    if (m_hover.mesh_idx >= 0 && (! hovered_facets().empty() || ! m_hover.strip.facets.empty()) && m_hover_area_model.is_initialized())
        if (GLShaderProgram *shader = wxGetApp().get_shader("flat"); shader != nullptr) {
            shader->start_using();
            shader->set_uniform("view_model_matrix", camera.get_view_matrix());
            shader->set_uniform("projection_matrix", camera.get_projection_matrix());
            m_hover_area_model.set_color({ 1.f, 0.4f, 0.4f, 0.25f });
            glsafe(::glEnable(GL_POLYGON_OFFSET_FILL));
            glsafe(::glPolygonOffset(-1.f, -1.f));
            m_hover_area_model.render();
            glsafe(::glDisable(GL_POLYGON_OFFSET_FILL));
            shader->stop_using();
        }

    if (m_hover.line.size() < 2)
        return;
    if (! m_hover_line_model.is_initialized()) {
        GLModel::Geometry init_data;
        init_data.format = { GLModel::Geometry::EPrimitiveType::LineStrip, GLModel::Geometry::EVertexLayout::P3 };
        init_data.reserve_vertices(m_hover.line.size());
        init_data.reserve_indices(m_hover.line.size());
        for (const WallLines::LinePoint &p : m_hover.line) {
            init_data.add_vertex(Vec3f(p.point.cast<float>()));
            init_data.add_index(unsigned(init_data.vertices_count() - 1));
        }
        m_hover_line_model.init_from(std::move(init_data));
    }
    GLShaderProgram *shader = OpenGLManager::get_gl_info().is_core_profile() ? wxGetApp().get_shader("dashed_thick_lines") : wxGetApp().get_shader("flat");
    if (shader == nullptr)
        return;
    shader->start_using();
    shader->set_uniform("view_model_matrix", camera.get_view_matrix());
    shader->set_uniform("projection_matrix", camera.get_projection_matrix());
    shader->set_uniform("width", 1.5f);
    m_hover_line_model.set_color(ColorRGBA::YELLOW());
    glsafe(::glDisable(GL_DEPTH_TEST));
    m_hover_line_model.render();
    glsafe(::glEnable(GL_DEPTH_TEST));
    shader->stop_using();
}



bool GLGizmoSeam::on_init()
{
    m_shortcut_key = WXK_CONTROL_P;

    m_desc["clipping_of_view"] = _u8L("Clipping of view") + ": ";
    m_desc["reset_direction"]  = _u8L("Reset direction");
    m_desc["cursor_size"]      = _u8L("Brush size") + ": ";
    m_desc["cursor_type"]      = _u8L("Brush shape") + ": ";
    m_desc["enforce_caption"]  = _u8L("Left mouse button") + ": ";
    m_desc["enforce"]          = _u8L("Enforce seam");
    m_desc["block_caption"]    = _u8L("Right mouse button") + ": ";
    m_desc["block"]            = _u8L("Block seam");
    m_desc["remove_caption"]   = _u8L("Shift + Left mouse button") + ": ";
    m_desc["remove"]           = _u8L("Remove selection");
    m_desc["remove_all"]       = _u8L("Remove all selection");
    m_desc["circle"]           = _u8L("Circle");
    m_desc["sphere"]           = _u8L("Sphere");
    m_desc["tool_type"]        = _u8L("Tool type") + ": ";
    m_desc["line"]             = _u8L("Line");
    m_desc["brush"]            = _u8L("Brush");
    m_desc["line_tooltip"]     = _u8L("Paints the highlighted line up the wall: the corner near the cursor (the middle of a rounded or chamfered "
                                      "one, or of the end of a thin wall), or else straight up and down through the cursor. "
                                      "A right click blocks the tinted area: the rounded corner or end, the wall or flat side between "
                                      "two corners, or a band on a round part. Shift + left click removes the painted line or area under the cursor.");
    m_desc["corner_angle"]     = _u8L("Corner angle") + ": ";
    m_desc["corner_angle_tooltip"] = _u8L("The outline has a corner where it turns by more than this.");
    m_desc["max_height"]       = _u8L("Max height") + ": ";
    m_desc["max_height_tooltip"] = _u8L("Paints at most this much of the height of a line or band, centered on the cursor. "
                                        "0 = all of it. A wall between two corners is always blocked whole.");
    m_desc["whole_line"]       = _u8L("whole line");
    m_desc["block_width"]      = _u8L("Block width") + ": ";
    m_desc["block_width_tooltip"] = _u8L("Width of the band a right click blocks on a wall without corners.");

    return true;
}



std::string GLGizmoSeam::on_get_name() const
{
    return _u8L("Seam painting");
}

void GLGizmoSeam::render_painter_gizmo()
{
    const Selection& selection = m_parent.get_selection();

    glsafe(::glEnable(GL_BLEND));
    glsafe(::glEnable(GL_DEPTH_TEST));

    render_triangles(selection);

    m_c->object_clipper()->render_cut();
    m_c->instances_hider()->render_cut();
    if (m_line_tool)
        render_hover();
    else
        render_cursor();

    glsafe(::glDisable(GL_BLEND));
}



void GLGizmoSeam::on_render_input_window(float x, float y, float bottom_limit)
{
    if (! m_c->selection_info()->model_object())
        return;

    const float approx_height = m_imgui->scaled(m_line_tool ? 17.f : 15.f);
    y = std::min(y, bottom_limit - approx_height);
    ImGuiPureWrap::set_next_window_pos(x, y, ImGuiCond_Always);
    ImGuiPureWrap::begin(get_name(), ImGuiWindowFlags_NoMove | ImGuiWindowFlags_AlwaysAutoResize | ImGuiWindowFlags_NoCollapse);

    // First calculate width of all the texts that are could possibly be shown. We will decide set the dialog width based on that:
    const float clipping_slider_left = std::max(ImGuiPureWrap::calc_text_size(m_desc.at("clipping_of_view")).x,
                                                ImGuiPureWrap::calc_text_size(m_desc.at("reset_direction")).x)
                                           + m_imgui->scaled(1.5f);
    const float cursor_size_slider_left = ImGuiPureWrap::calc_text_size(m_desc.at("cursor_size")).x + m_imgui->scaled(1.f);

    const float cursor_type_radio_left   = ImGuiPureWrap::calc_text_size(m_desc["cursor_type"]).x + m_imgui->scaled(1.f);
    const float cursor_type_radio_sphere = ImGuiPureWrap::calc_text_size(m_desc["sphere"]).x + m_imgui->scaled(2.5f);
    const float cursor_type_radio_circle = ImGuiPureWrap::calc_text_size(m_desc["circle"]).x + m_imgui->scaled(2.5f);

    const float button_width = ImGuiPureWrap::calc_text_size(m_desc.at("remove_all")).x + m_imgui->scaled(1.f);
    const float minimal_slider_width = m_imgui->scaled(4.f);

    float caption_max    = 0.f;
    float total_text_max = 0.f;
    for (const auto &t : std::array<std::string, 3>{"enforce", "block", "remove"}) {
        caption_max    = std::max(caption_max, ImGuiPureWrap::calc_text_size(m_desc[t + "_caption"]).x);
        total_text_max = std::max(total_text_max, ImGuiPureWrap::calc_text_size(m_desc[t]).x);
    }
    total_text_max += caption_max + m_imgui->scaled(1.f);
    caption_max    += m_imgui->scaled(1.f);

    const float sliders_left_width = std::max(cursor_size_slider_left, clipping_slider_left);
    const float slider_icon_width  = ImGuiPureWrap::get_slider_icon_size().x;
    float       window_width       = minimal_slider_width + sliders_left_width + slider_icon_width;
    window_width = std::max(window_width, total_text_max);
    window_width = std::max(window_width, button_width);
    window_width = std::max(window_width, cursor_type_radio_left + cursor_type_radio_sphere + cursor_type_radio_circle);

    auto draw_text_with_caption = [&caption_max](const std::string& caption, const std::string& text) {
        ImGuiPureWrap::text_colored(ImGuiPureWrap::COL_ORANGE_LIGHT, caption);
        ImGui::SameLine(caption_max);
        ImGuiPureWrap::text(text);
    };

    for (const auto &t : std::array<std::string, 3>{"enforce", "block", "remove"})
        draw_text_with_caption(m_desc.at(t + "_caption"), m_desc.at(t));

    ImGui::Separator();

    const float max_tooltip_width = ImGui::GetFontSize() * 20.0f;

    // Fork: Line (default) or the stock brush.
    ImGui::AlignTextToFramePadding();
    ImGuiPureWrap::text(m_desc.at("tool_type"));
    ImGui::SameLine(sliders_left_width);
    if (ImGuiPureWrap::radio_button(m_desc.at("line"), m_line_tool)) {
        m_line_tool = true;
        m_parent.set_as_dirty();
    }
    if (ImGui::IsItemHovered())
        ImGuiPureWrap::tooltip(m_desc.at("line_tooltip"), max_tooltip_width);
    ImGui::SameLine();
    if (ImGuiPureWrap::radio_button(m_desc.at("brush"), ! m_line_tool)) {
        m_line_tool = false;
        clear_hover();
        m_parent.set_as_dirty();
    }

    if (m_line_tool) {
        auto slider = [&](const char *name, const char *id, float *value, float min, float max, const char *format) {
            ImGui::AlignTextToFramePadding();
            ImGuiPureWrap::text(m_desc.at(name));
            const std::string &tooltip = m_desc.at(std::string(name) + "_tooltip");
            if (ImGui::IsItemHovered())
                ImGuiPureWrap::tooltip(tooltip, max_tooltip_width);
            ImGui::SameLine(sliders_left_width);
            ImGui::PushItemWidth(window_width - sliders_left_width - slider_icon_width);
            if (m_imgui->slider_float(id, value, min, max, format, 1.0f, true, from_u8(tooltip))) {
                *value = std::max(min, *value);
                clear_hover();
            }
        };
        slider("corner_angle", "##corner_angle", &m_corner_angle, 5.f, 90.f, "%.0f°");
        // 0 shown as "0 (whole line)".
        const std::string whole = "%.0f (" + m_desc.at("whole_line") + ")";
        slider("max_height", "##max_height", &m_max_height, 0.f, 100.f, m_max_height > 0.f ? "%.1f mm" : whole.c_str());
        slider("block_width", "##block_width", &m_block_width, 0.5f, 50.f, "%.1f mm");
    } else {
        ImGui::AlignTextToFramePadding();
        ImGuiPureWrap::text(m_desc.at("cursor_size"));
        ImGui::SameLine(sliders_left_width);
        ImGui::PushItemWidth(window_width - sliders_left_width - slider_icon_width);
        m_imgui->slider_float("##cursor_radius", &m_cursor_radius, CursorRadiusMin, CursorRadiusMax, "%.2f", 1.0f, true, _L("Alt + Mouse wheel"));

        ImGui::AlignTextToFramePadding();
        ImGuiPureWrap::text(m_desc.at("cursor_type"));

        float cursor_type_offset = cursor_type_radio_left + (window_width - cursor_type_radio_left - cursor_type_radio_sphere - cursor_type_radio_circle + m_imgui->scaled(0.5f)) / 2.f;
        ImGui::SameLine(cursor_type_offset);
        ImGui::PushItemWidth(cursor_type_radio_sphere);
        if (ImGuiPureWrap::radio_button(m_desc["sphere"], m_cursor_type == TriangleSelector::CursorType::SPHERE))
            m_cursor_type = TriangleSelector::CursorType::SPHERE;

        if (ImGui::IsItemHovered())
            ImGuiPureWrap::tooltip(_u8L("Paints all facets inside, regardless of their orientation."), max_tooltip_width);

        ImGui::SameLine(cursor_type_offset + cursor_type_radio_sphere);
        ImGui::PushItemWidth(cursor_type_radio_circle);
        if (ImGuiPureWrap::radio_button(m_desc["circle"], m_cursor_type == TriangleSelector::CursorType::CIRCLE))
            m_cursor_type = TriangleSelector::CursorType::CIRCLE;

        if (ImGui::IsItemHovered())
            ImGuiPureWrap::tooltip(_u8L("Ignores facets facing away from the camera."), max_tooltip_width);
    }

    ImGui::Separator();
    if (m_c->object_clipper()->get_position() == 0.f) {
        ImGui::AlignTextToFramePadding();
        ImGuiPureWrap::text(m_desc.at("clipping_of_view"));
    }
    else {
        if (ImGuiPureWrap::button(m_desc.at("reset_direction"))) {
            wxGetApp().CallAfter([this](){
                    m_c->object_clipper()->set_position_by_ratio(-1., false);
                });
        }
    }

    auto clp_dist = float(m_c->object_clipper()->get_position());
    ImGui::SameLine(sliders_left_width);
    ImGui::PushItemWidth(window_width - sliders_left_width - slider_icon_width);
    if (m_imgui->slider_float("##clp_dist", &clp_dist, 0.f, 1.f, "%.2f", 1.0f, true, from_u8(GUI::shortkey_ctrl_prefix()) + _L("Mouse wheel")))
        m_c->object_clipper()->set_position_by_ratio(clp_dist, true);

    ImGui::Separator();
    if (ImGuiPureWrap::button(m_desc.at("remove_all"))) {
        Plater::TakeSnapshot snapshot(wxGetApp().plater(), _L("Reset selection"), UndoRedo::SnapshotType::GizmoAction);
        ModelObject         *mo  = m_c->selection_info()->model_object();
        int                  idx = -1;
        for (ModelVolume *mv : mo->volumes)
            if (mv->is_model_part()) {
                ++idx;
                m_triangle_selectors[idx]->reset();
                m_triangle_selectors[idx]->request_update_render_data();
            }

        update_model_object();
        m_parent.set_as_dirty();
    }

    const ImVec2 window_pos = ImGui::GetWindowPos(), window_size = ImGui::GetWindowSize();
    m_window_min = Vec2d(window_pos.x, window_pos.y);
    m_window_max = m_window_min + Vec2d(window_size.x, window_size.y);

    ImGuiPureWrap::end();
}



void GLGizmoSeam::update_model_object() const
{
    bool updated = false;
    ModelObject* mo = m_c->selection_info()->model_object();
    int idx = -1;
    for (ModelVolume* mv : mo->volumes) {
        if (! mv->is_model_part())
            continue;
        ++idx;
        updated |= mv->seam_facets.set(*m_triangle_selectors[idx]);
    }

    if (updated) {
        const ModelObjectPtrs& mos = wxGetApp().model().objects;
        wxGetApp().obj_list()->update_info_items(std::find(mos.begin(), mos.end(), mo) - mos.begin());

        m_parent.post_event(SimpleEvent(EVT_GLCANVAS_SCHEDULE_BACKGROUND_PROCESS));
    }
}



void GLGizmoSeam::update_from_model_object()
{
    wxBusyCursor wait;

    const ModelObject* mo = m_c->selection_info()->model_object();
    clear_hover();
    m_triangle_selectors.clear();

    int volume_id = -1;
    for (const ModelVolume* mv : mo->volumes) {
        if (! mv->is_model_part())
            continue;

        ++volume_id;

        // This mesh does not account for the possible Z up SLA offset.
        const TriangleMesh* mesh = &mv->mesh();

        m_triangle_selectors.emplace_back(std::make_unique<TriangleSelectorGUI>(*mesh));
        // Reset of TriangleSelector is done inside TriangleSelectorGUI's constructor, so we don't need it to perform it again in deserialize().
        m_triangle_selectors.back()->deserialize(mv->seam_facets.get_data(), false);
        m_triangle_selectors.back()->request_update_render_data();
    }
}


PainterGizmoType GLGizmoSeam::get_painter_type() const
{
    return PainterGizmoType::SEAM;
}

wxString GLGizmoSeam::handle_snapshot_action_name(bool shift_down, GLGizmoPainterBase::Button button_down) const
{
    wxString action_name;
    if (shift_down)
        action_name = _L("Remove selection");
    else {
        if (button_down == Button::Left)
            action_name = _L("Enforce seam");
        else
            action_name = _L("Block seam");
    }
    return action_name;
}

} // namespace Slic3r::GUI
