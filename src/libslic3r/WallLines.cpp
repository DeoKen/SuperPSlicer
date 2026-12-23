#include "WallLines.hpp"

#include <algorithm>
#include <cmath>
#include <deque>
#include <limits>
#include <map>
#include <unordered_set>

#include "AABBTreeIndirect.hpp"
#include "Geometry.hpp"
#include "TriangleMesh.hpp"

namespace Slic3r {

// A facet or an edge rising less than this per mm is flat (about 6 degrees): not a wall, not a line up a wall.
static constexpr double MinSlope = 0.1;
// Turns below this (degrees) are not kept as corners at all.
static constexpr double MinTurn = 2.;
// Facets facing within this of each other (degrees) are one flat side.
static constexpr double MaxFlatTurn = 2.;
// A corner goes on in the next edge if that one is not bent more than this (degrees).
static constexpr double MaxBend = 60.;

WallLines::WallLines(const indexed_triangle_set &its, const Transform3d &trafo) : m_trafo(trafo), m_neighbors(its_face_neighbors_par(its))
{
    m_vertices.reserve(its.vertices.size());
    for (const stl_vertex &v : its.vertices)
        m_vertices.emplace_back(trafo * v.cast<double>());
    m_facets.assign(its.indices.begin(), its.indices.end());

    m_directions.reserve(m_facets.size());
    for (size_t f = 0; f < m_facets.size(); ++ f) {
        const Vec3d  n      = (vertex(f, 1) - vertex(f, 0)).cross(vertex(f, 2) - vertex(f, 0));
        const Vec2d  h(n.x(), n.y());
        const double length = n.norm(), across = h.norm();
        m_directions.emplace_back(length > 0. && across > MinSlope * length ? Vec2f((h / across).cast<float>()) : Vec2f(Vec2f::Zero()));
    }

    m_facet_edges.assign(m_facets.size(), Vec3i(-1, -1, -1));
    m_vertex_edges_start.assign(m_vertices.size() + 1, 0);
    for (int f = 0; f < int(m_facets.size()); ++ f)
        for (int i = 0; i < 3; ++ i) {
            const int g = m_neighbors[f][i];
            if (g <= f || is_flat(f) || is_flat(g))
                continue;
            int          v0 = m_facets[f][i], v1 = m_facets[f][(i + 1) % 3];
            const Vec3d  d  = m_vertices[v1] - m_vertices[v0];
            const double t  = turn(f, g);
            if (t < MinTurn || std::abs(d.z()) <= MinSlope * d.norm())
                continue;
            if (d.z() < 0.)
                std::swap(v0, v1);
            const int side = shared_side(g, f);
            if (side < 0)
                continue;
            m_facet_edges[f][i]    = int(m_edges.size());
            m_facet_edges[g][side] = int(m_edges.size());
            ++ m_vertex_edges_start[v0 + 1];
            ++ m_vertex_edges_start[v1 + 1];
            m_edges.push_back({ v0, v1, f, float(t) });
        }
    for (size_t i = 1; i < m_vertex_edges_start.size(); ++ i)
        m_vertex_edges_start[i] += m_vertex_edges_start[i - 1];
    m_vertex_edges.resize(2 * m_edges.size());
    std::vector<int> next(m_vertex_edges_start);
    for (int e = 0; e < int(m_edges.size()); ++ e) {
        m_vertex_edges[next[m_edges[e].v0] ++] = e;
        m_vertex_edges[next[m_edges[e].v1] ++] = e;
    }
}

double WallLines::turn(int facet1, int facet2) const
{
    const Vec2f &a = m_directions[facet1], &b = m_directions[facet2];
    return Geometry::rad2deg(std::abs(std::atan2(double(a.x() * b.y() - a.y() * b.x()), double(a.dot(b)))));
}

int WallLines::shared_side(int facet, int neighbor) const
{
    for (int i = 0; i < 3; ++ i)
        if (m_neighbors[facet][i] == neighbor)
            return i;
    return -1;
}

static double distance_to_segment(const Vec3d &p, const Vec3d &a, const Vec3d &b)
{
    const Vec3d  v  = b - a;
    const double l2 = v.squaredNorm();
    const double t  = l2 > 0. ? std::clamp((p - a).dot(v) / l2, 0., 1.) : 0.;
    return (a + t * v - p).norm();
}

WallLines::Line WallLines::corner_line(int facet, const Vec3d &point, double max_distance, double corner_angle) const
{
    // The nearest corner, over the surface.
    int    best          = -1;
    double best_distance = max_distance;
    std::unordered_set<int> visited{ facet };
    std::deque<int>         queue{ facet };
    while (! queue.empty()) {
        const int f = queue.front();
        queue.pop_front();
        for (int i = 0; i < 3; ++ i) {
            const double distance = distance_to_segment(point, vertex(f, i), vertex(f, (i + 1) % 3));
            if (distance > max_distance)
                continue;
            if (const int e = m_facet_edges[f][i]; e >= 0 && m_edges[e].turn > corner_angle && (best < 0 || distance < best_distance)) {
                best          = e;
                best_distance = distance;
            }
            if (const int g = m_neighbors[f][i]; g >= 0 && visited.insert(g).second)
                queue.push_back(g);
        }
    }
    if (best < 0)
        return {};

    // Both ways, always up or always down. A bit rounder on the way is still the same corner (half the angle).
    auto next_edge = [this, corner_angle](int edge, bool up) {
        const Edge  &from = m_edges[edge];
        const int    v    = up ? from.v1 : from.v0;
        const Vec3d  dir  = (m_vertices[from.v1] - m_vertices[from.v0]).normalized();
        int          out  = -1;
        double       straightest = std::cos(Geometry::deg2rad(MaxBend));
        for (int i = m_vertex_edges_start[v]; i < m_vertex_edges_start[v + 1]; ++ i) {
            const Edge &to = m_edges[m_vertex_edges[i]];
            if (m_vertex_edges[i] == edge || (up ? to.v0 : to.v1) != v || to.turn <= 0.5 * corner_angle)
                continue;
            if (const double c = dir.dot((m_vertices[to.v1] - m_vertices[to.v0]).normalized()); c > straightest) {
                straightest = c;
                out         = m_vertex_edges[i];
            }
        }
        return out;
    };
    std::deque<int> edges{ best };
    for (int e; (e = next_edge(edges.back(), true)) >= 0;)
        edges.push_back(e);
    for (int e; (e = next_edge(edges.front(), false)) >= 0;)
        edges.push_front(e);

    Line out;
    out.reserve(edges.size() + 1);
    for (int e : edges)
        out.push_back({ m_vertices[m_edges[e].v0], m_edges[e].facet });
    out.push_back({ m_vertices[m_edges[edges.back()].v1], m_edges[edges.back()].facet });
    return out;
}

WallLines::Line WallLines::straight_line(int facet, const Vec3d &point) const
{
    if (is_flat(facet))
        return {};
    // The surface cut by the vertical plane through the point that faces the way the facet does.
    const Vec2d across(- m_directions[facet].y(), m_directions[facet].x());
    // A vertex on the plane counts as on its positive side, so the plane always crosses two sides of a facet or none.
    auto side = [&across, &point](const Vec3d &v) { return across.x() * (v.x() - point.x()) + across.y() * (v.y() - point.y()); };
    auto crossing = [this, &side](int f, int i) -> std::optional<Vec3d> {
        const Vec3d  a = vertex(f, i), b = vertex(f, (i + 1) % 3);
        const double da = side(a), db = side(b);
        if ((da >= 0.) == (db >= 0.))
            return {};
        return Vec3d(a + (b - a) * (da / (da - db)));
    };

    // Up or down from the point. The facet of a point is the one before it.
    auto trace = [this, &crossing, &point, facet](bool up) {
        Line   out;
        Vec3d  at    = point;
        int    f     = facet;
        int    enter = -1;
        for (size_t guard = 0; guard < m_facets.size(); ++ guard) {
            int   exit = -1;
            Vec3d exit_point;
            for (int i = 0; i < 3; ++ i)
                if (i != enter)
                    if (const std::optional<Vec3d> p = crossing(f, i); p && (exit < 0 || (p->z() > exit_point.z()) == up)) {
                        exit       = i;
                        exit_point = *p;
                    }
            if (exit < 0)
                break;
            const Vec3d  d      = exit_point - at;
            const double length = d.norm();
            if (length > 1e-6) {
                // The wall ends: turning back down (up), or flat (but not at a tiny step of a rough mesh).
                const double rise = up ? d.z() : - d.z();
                if (rise <= 0. || (rise <= MinSlope * length && length > 0.02))
                    break;
                out.push_back({ exit_point, f });
                at = exit_point;
            }
            const int g = m_neighbors[f][exit];
            if (g < 0)
                break;
            enter = shared_side(g, f);
            if (enter < 0)
                break;
            f = g;
        }
        return out;
    };

    const Line up = trace(true), down = trace(false);
    Line out;
    out.reserve(up.size() + down.size() + 1);
    for (auto it = down.rbegin(); it != down.rend(); ++ it)
        out.push_back(*it);
    out.push_back({ point, facet });
    for (const LinePoint &p : up) {
        // The facet of a point is the one after it.
        out.back().facet = p.facet;
        out.push_back(p);
    }
    return out.size() < 2 ? Line() : out;
}

WallLines::Wall WallLines::wall(int facet, double corner_angle) const
{
    Wall out;
    if (is_flat(facet))
        return out;

    std::vector<char> inside(m_facets.size(), 0);
    inside[facet] = 1;
    out.facets.push_back(facet);
    for (size_t i = 0; i < out.facets.size(); ++ i) {
        const int f = out.facets[i];
        for (int g : m_neighbors[f])
            if (g >= 0 && ! inside[g] && ! is_flat(g) && turn(f, g) <= corner_angle) {
                inside[g] = 1;
                out.facets.push_back(g);
            }
    }

    // All around if it faces every direction...
    std::vector<double> angles;
    angles.reserve(out.facets.size());
    for (int f : out.facets)
        angles.push_back(Geometry::rad2deg(std::atan2(double(m_directions[f].y()), double(m_directions[f].x()))));
    std::sort(angles.begin(), angles.end());
    double gap = angles.front() + 360. - angles.back();
    for (size_t i = 1; i < angles.size(); ++ i)
        gap = std::max(gap, angles[i] - angles[i - 1]);
    out.closed = gap <= corner_angle + 1.;

    // ... or if both sides of a corner along most of its height belong to it (a drop shape).
    if (! out.closed) {
        double z_min = std::numeric_limits<double>::max(), z_max = - z_min, corner = 0.;
        for (int f : out.facets)
            for (int i = 0; i < 3; ++ i) {
                z_min = std::min(z_min, vertex(f, i).z());
                z_max = std::max(z_max, vertex(f, i).z());
                if (const int e = m_facet_edges[f][i]; e >= 0 && m_edges[e].facet == f && m_edges[e].turn > corner_angle && inside[m_neighbors[f][i]])
                    corner += m_vertices[m_edges[e].v1].z() - m_vertices[m_edges[e].v0].z();
            }
        out.closed = corner > 0.5 * (z_max - z_min);
    }
    return out;
}

std::vector<int> WallLines::flat_side(int facet, double min_width) const
{
    std::vector<int> out;
    if (is_flat(facet))
        return out;
    const Vec2d across(- m_directions[facet].y(), m_directions[facet].x());
    double      from = std::numeric_limits<double>::max(), to = - from;
    std::unordered_set<int> visited{ facet };
    out.push_back(facet);
    for (size_t k = 0; k < out.size(); ++ k) {
        const int f = out[k];
        for (int i = 0; i < 3; ++ i) {
            const double x = across.dot(vertex(f, i).head<2>());
            from = std::min(from, x);
            to   = std::max(to, x);
            // Compared with the first facet: a round wall is not followed around.
            if (const int g = m_neighbors[f][i]; g >= 0 && ! is_flat(g) && turn(facet, g) <= MaxFlatTurn && visited.insert(g).second)
                out.push_back(g);
        }
    }
    if (to - from < min_width)
        out.clear();
    return out;
}

WallLines::Strip WallLines::strip(int facet, const Vec3d &point, double width, double z_min, double z_max) const
{
    Strip out;
    out.center     = Vec3d(point.x(), point.y(), 0.5 * (z_min + z_max));
    out.across     = Vec3d(- m_directions[facet].y(), m_directions[facet].x(), 0.);
    out.half_width = 0.5 * width;
    out.z_min      = z_min;
    out.z_max      = z_max;
    if (is_flat(facet))
        return out;

    // Over the facet sides within the band.
    const Vec2d half_size(out.half_width, 0.5 * (z_max - z_min));
    auto to_band = [&out](const Vec3d &v) { return Vec2d((v - out.center).dot(out.across), v.z() - out.center.z()); };
    std::unordered_set<int> visited{ facet };
    out.facets.push_back(facet);
    for (size_t k = 0; k < out.facets.size(); ++ k) {
        const int f = out.facets[k];
        for (int i = 0; i < 3; ++ i)
            if (const int g = m_neighbors[f][i]; g >= 0 && ! is_flat(g) && turn(f, g) < 90. &&
                TriangleSelector::Band::is_segment_inside(to_band(vertex(f, i)), to_band(vertex(f, (i + 1) % 3)), half_size) &&
                visited.insert(g).second)
                out.facets.push_back(g);
    }
    return out;
}

indexed_triangle_set WallLines::facets_mesh(const std::vector<int> &facets) const
{
    indexed_triangle_set out;
    out.vertices.reserve(3 * facets.size());
    out.indices.reserve(facets.size());
    for (int f : facets) {
        const int n = int(out.vertices.size());
        for (int i = 0; i < 3; ++ i)
            out.vertices.emplace_back(vertex(f, i).cast<float>());
        out.indices.emplace_back(n, n + 1, n + 2);
    }
    return out;
}

indexed_triangle_set WallLines::strip_mesh(const Strip &strip) const
{
    indexed_triangle_set out;
    std::vector<Vec3d>   polygon, clipped;
    for (int f : strip.facets) {
        polygon = { vertex(f, 0), vertex(f, 1), vertex(f, 2) };
        // Inside where the value is positive.
        auto clip = [&polygon, &clipped](auto value) {
            clipped.clear();
            for (size_t i = 0; i < polygon.size(); ++ i) {
                const Vec3d &a = polygon[i], &b = polygon[(i + 1) % polygon.size()];
                const double va = value(a), vb = value(b);
                if (va >= 0.)
                    clipped.push_back(a);
                if ((va >= 0.) != (vb >= 0.))
                    clipped.push_back(a + (b - a) * (va / (va - vb)));
            }
            std::swap(polygon, clipped);
        };
        clip([&strip](const Vec3d &v) { return strip.half_width - (v - strip.center).dot(strip.across); });
        clip([&strip](const Vec3d &v) { return strip.half_width + (v - strip.center).dot(strip.across); });
        clip([&strip](const Vec3d &v) { return strip.z_max - v.z(); });
        clip([&strip](const Vec3d &v) { return v.z() - strip.z_min; });
        const int n = int(out.vertices.size());
        for (const Vec3d &v : polygon)
            out.vertices.emplace_back(v.cast<float>());
        for (int i = 2; i < int(polygon.size()); ++ i)
            out.indices.emplace_back(n, n + i - 1, n + i);
    }
    return out;
}

// The brush along a piece of a line. Its pieces are not as small as the ones of the painting brush (a fifth of its
// radius): half the radius still paints a band without gaps, with far fewer triangles.
class LineCursor : public TriangleSelector::Capsule3D
{
public:
    LineCursor(const Vec3f &a, const Vec3f &b, const Vec3f &source, float radius_world, const Transform3d &trafo)
        : TriangleSelector::Capsule3D(a, b, source, radius_world, trafo, TriangleSelector::ClippingPlane())
    { m_edge_limit = 0.5f * this->radius; }
};

// The line without the points in the middle of its straight parts.
static WallLines::Line simplify(const WallLines::Line &line, double tolerance)
{
    WallLines::Line out;
    size_t first = 0;
    while (first + 1 < line.size()) {
        out.push_back(line[first]);
        // The farthest point so that the ones between are within the tolerance (at most twice as far every time).
        auto fits = [&line, first, tolerance](size_t last) {
            for (size_t i = first + 1; i < last; ++ i)
                if (distance_to_segment(line[i].point, line[first].point, line[last].point) > tolerance)
                    return false;
            return true;
        };
        size_t last = first + 1;
        for (size_t step = 1; last + step < line.size() && fits(last + step); step *= 2)
            last += step;
        first = last;
    }
    if (! line.empty())
        out.push_back(line.back());
    return out;
}

void WallLines::paint_line(TriangleSelector &selector, const Line &line, double radius, TriangleStateType state) const
{
    const Transform3d inverse       = m_trafo.inverse();
    Transform3d       trafo_no_move = m_trafo;
    trafo_no_move.translation().setZero();
    const Line        pieces        = simplify(line, 0.1 * radius);
    for (size_t i = 0; i + 1 < pieces.size(); ++ i) {
        if ((pieces[i + 1].point - pieces[i].point).norm() < EPSILON)
            continue;
        const int   f      = pieces[i].facet;
        const Vec3f a      = (inverse * pieces[i].point).cast<float>();
        const Vec3f b      = (inverse * pieces[i + 1].point).cast<float>();
        // Looking straight at the facet, for the cursor to find a facet larger than itself.
        const Vec3d normal = (vertex(f, 1) - vertex(f, 0)).cross(vertex(f, 2) - vertex(f, 0)).normalized();
        const Vec3f source = (inverse * (pieces[i].point + 10. * normal)).cast<float>();
        selector.select_patch(f, std::make_unique<LineCursor>(a, b, source, float(radius), m_trafo), state, trafo_no_move, true);
    }
}

void WallLines::paint_strip(TriangleSelector &selector, const Strip &strip, TriangleStateType state) const
{
    if (strip.facets.empty())
        return;
    Transform3d trafo_no_move = m_trafo;
    trafo_no_move.translation().setZero();
    selector.select_patch(strip.facets.front(),
        std::make_unique<TriangleSelector::Band>(strip.center, strip.across, strip.half_width, strip.z_min, strip.z_max, strip.facets, m_trafo),
        state, trafo_no_move, true);
}

WallLines::Line clip_line_height(const WallLines::Line &line, double z, double height)
{
    if (line.size() < 2 || height <= 0. || line.back().point.z() - line.front().point.z() <= height)
        return line;
    const double z_min = std::clamp(z - 0.5 * height, line.front().point.z(), line.back().point.z() - height);
    const double z_max = z_min + height;
    WallLines::Line out;
    for (size_t i = 0; i + 1 < line.size(); ++ i) {
        const Vec3d &a = line[i].point, &b = line[i + 1].point;
        if (b.z() <= z_min || a.z() >= z_max)
            continue;
        auto at = [&a, &b](double h) { return Vec3d(a + (b - a) * ((h - a.z()) / (b.z() - a.z()))); };
        if (out.empty())
            out.push_back({ a.z() < z_min ? at(z_min) : a, line[i].facet });
        out.back().facet = line[i].facet;
        out.push_back({ b.z() > z_max ? at(z_max) : b, line[i].facet });
    }
    return out;
}

} // namespace Slic3r
