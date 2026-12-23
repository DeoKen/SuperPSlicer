#include "WallLines.hpp"

#include <algorithm>
#include <cmath>
#include <deque>
#include <limits>
#include <map>
#include <unordered_set>

#include <tbb/blocked_range.h>
#include <tbb/enumerable_thread_specific.h>
#include <tbb/parallel_for.h>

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
// Roundings: a straight piece of the outline at least this long is a side (mm)...
static constexpr double MinSide = 2.;
// ... and what is between two sides is a rounding if they are at most this far apart (mm), else a round wall...
static constexpr double MaxRounding = 8.;
// ... not longer than this (mm): the round end of a thin wall gets long where it leans a lot...
static constexpr double MaxRoundingLength = 40.;
// ... and does not turn more than this (degrees): a round part with one flat side.
static constexpr double MaxRoundingTurn = 225.;
// Less than this is a sharp corner (mm).
static constexpr double MinRounding = 0.05;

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
    find_roundings();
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

Vec3d WallLines::RoundingCut::at(double length, double z, int &facet) const
{
    for (size_t i = 0; i < facets.size(); ++ i) {
        const Vec2d  a = points[i].cast<double>(), b = points[i + 1].cast<double>();
        const double l = (b - a).norm();
        if (length <= l || i + 1 == facets.size()) {
            facet = facets[i];
            const Vec2d p = l > 0. ? Vec2d(a + (b - a) * std::clamp(length / l, 0., 1.)) : a;
            return { p.x(), p.y(), z };
        }
        length -= l;
    }
    return Vec3d::Zero();
}

// Degrees from a to b, positive to the left.
static double signed_turn(const Vec2f &a, const Vec2f &b)
{
    return Geometry::rad2deg(std::atan2(double(a.x()) * b.y() - double(a.y()) * b.x(), double(a.dot(b))));
}

void WallLines::find_roundings(const std::vector<Vec2f> &points, const std::vector<int> &facets, std::vector<RoundingCut> &out) const
{
    // points: closed, points[i] to points[i + 1] on facets[i], the part on its left.
    const size_t n = facets.size();
    if (n < 3)
        return;
    std::vector<double> length(n);
    std::vector<Vec2f>  facing(n);
    // Tiny pieces have no reliable direction, they face the way the one before does.
    static constexpr double Tiny = 0.004;
    for (size_t i = 0; i < n; ++ i) {
        const Vec2f d = points[(i + 1) % n] - points[i];
        length[i] = d.norm();
        facing[i] = length[i] < Tiny ? Vec2f(Vec2f::Zero()) : is_flat(facets[i]) ? Vec2f(d.y() / length[i], - d.x() / length[i]) : m_directions[facets[i]];
    }
    // Start where the outline turns.
    size_t start = n;
    Vec2f  last  = Vec2f::Zero();
    for (size_t k = 0; k < 2 * n && start == n; ++ k) {
        const Vec2f &d = facing[k % n];
        if (d == Vec2f::Zero())
            continue;
        if (last != Vec2f::Zero() && std::abs(signed_turn(last, d)) > 0.5)
            start = k % n;
        last = d;
    }
    if (start == n)
        return;

    // Straight pieces of the outline.
    struct Piece { size_t from, to; double length; Vec2f first, last; };
    std::vector<Piece> pieces;
    for (size_t k = 0; k < n; ++ k) {
        const size_t i = (start + k) % n;
        const Vec2f &d = facing[i];
        if (d != Vec2f::Zero() && (pieces.empty() || std::abs(signed_turn(pieces.back().last, d)) > 0.5 || std::abs(signed_turn(pieces.back().first, d)) > MaxFlatTurn))
            pieces.push_back({ k, k, 0., d, d });
        Piece &piece = pieces.back();
        piece.to      = k + 1;
        piece.length += length[i];
        if (d != Vec2f::Zero())
            piece.last = d;
    }
    std::vector<size_t> sides;
    for (size_t i = 0; i < pieces.size(); ++ i)
        if (pieces[i].length >= MinSide)
            sides.push_back(i);

    for (size_t s = 0; s < sides.size(); ++ s) {
        const size_t first = sides[s], count = (sides[(s + 1) % sides.size()] + pieces.size() - first - 1) % pieces.size();
        if (count == 0)
            continue;
        double width = 0.;
        for (size_t k = 1; k <= count; ++ k)
            width += pieces[(first + k) % pieces.size()].length;
        auto point_at = [&points, start, n](size_t k) { return points[(start + k) % n]; };
        if (width < MinRounding || width > MaxRoundingLength ||
            (point_at(pieces[(first + 1) % pieces.size()].from) - point_at(pieces[(first + count) % pieces.size()].to)).norm() > MaxRounding)
            continue;
        // The turn done at every piece.
        std::vector<double> turned;
        double              sum  = 0.;
        Vec2f               from = pieces[first].last;
        for (size_t k = 1; k <= count + 1; ++ k) {
            const Piece &piece = pieces[(first + k) % pieces.size()];
            sum += signed_turn(from, piece.first);
            turned.push_back(sum);
            sum += signed_turn(piece.first, piece.last);
            from = piece.last;
        }
        const double turn = turned.back();
        if (std::abs(turn) < MinTurn || std::abs(turn) > MaxRoundingTurn)
            continue;
        // The middle of the pieces where about half of the turn is done (the flat end between two fillets), else the
        // point between the pieces before and after.
        double at = 0., begin = -1., end = -1., before = 0.;
        for (size_t k = 1; k <= count; ++ k) {
            const double part = turned[k - 1] / turn, l = pieces[(first + k) % pieces.size()].length;
            if (part < 0.4)
                before = at + l;
            else if (part <= 0.6) {
                if (begin < 0.)
                    begin = at;
                end = at + l;
            }
            at += l;
        }
        RoundingCut cut;
        cut.middle = float(begin < 0. ? before : 0.5 * (begin + end));
        cut.width  = float(width);
        cut.turn   = float(turn);
        const double half = Geometry::deg2rad(0.5 * turn);
        const Vec2f &d    = pieces[first].last;
        cut.direction = Vec2f(float(std::cos(half) * d.x() - std::sin(half) * d.y()), float(std::sin(half) * d.x() + std::cos(half) * d.y()));
        std::vector<size_t> parts;
        for (size_t k = 1; k <= count; ++ k)
            for (size_t j = pieces[(first + k) % pieces.size()].from; j < pieces[(first + k) % pieces.size()].to; ++ j)
                parts.push_back((start + j) % n);
        // Tiny pieces of the sides, cut right at a vertex, are not of the rounding.
        const Vec2f &side1 = pieces[first].last, &side2 = pieces[(first + count + 1) % pieces.size()].first;
        auto of_side = [this, &length, &facets, &side1, &side2](size_t i) {
            const Vec2f &d = m_directions[facets[i]];
            return length[i] < Tiny && (d == Vec2f::Zero() || std::abs(signed_turn(side1, d)) < MaxFlatTurn || std::abs(signed_turn(side2, d)) < MaxFlatTurn);
        };
        while (parts.size() > 1 && of_side(parts.back()))
            parts.pop_back();
        size_t skip = 0;
        while (skip + 1 < parts.size() && of_side(parts[skip]))
            ++ skip;
        for (size_t k = skip; k < parts.size(); ++ k) {
            cut.points.push_back(points[parts[k]]);
            cut.facets.push_back(facets[parts[k]]);
        }
        cut.points.push_back(points[(parts.back() + 1) % n]);
        out.push_back(std::move(cut));
    }
}

void WallLines::find_roundings()
{
    if (m_facets.empty())
        return;
    double z_max = - std::numeric_limits<double>::max();
    m_z_min      = - z_max;
    for (const Vec3i &f : m_facets)
        for (int i = 0; i < 3; ++ i) {
            m_z_min = std::min(m_z_min, m_vertices[f[i]].z());
            z_max   = std::max(z_max, m_vertices[f[i]].z());
        }
    m_layer_step = std::max(m_layer_step, (z_max - m_z_min) / 2000.);
    const size_t num_layers = size_t(std::max(0., std::ceil((z_max - m_z_min) / m_layer_step - 0.5)));
    m_roundings.resize(num_layers);

    // The facets cut by every layer.
    auto layers_of = [this, num_layers](int f) {
        const double a = vertex(f, 0).z(), b = vertex(f, 1).z(), c = vertex(f, 2).z();
        auto layer = [this, num_layers](double z) { return size_t(std::clamp(std::floor((z - m_z_min) / m_layer_step - 0.5) , -1., double(num_layers) - 1.) + 1.); };
        // One more on both sides against rounding errors, a facet not cut is skipped later.
        const size_t from = layer(std::min({ a, b, c })), to = layer(std::max({ a, b, c }));
        return std::make_pair(from > 0 ? from - 1 : 0, std::min(to + 1, num_layers));
    };
    std::vector<size_t> starts(num_layers + 1, 0);
    for (int f = 0; f < int(m_facets.size()); ++ f)
        for (auto [l, end] = layers_of(f); l < end; ++ l)
            ++ starts[l + 1];
    for (size_t l = 1; l < starts.size(); ++ l)
        starts[l] += starts[l - 1];
    std::vector<int>    cut(starts.back());
    std::vector<size_t> next(starts);
    for (int f = 0; f < int(m_facets.size()); ++ f)
        for (auto [l, end] = layers_of(f); l < end; ++ l)
            cut[next[l] ++] = f;

    // The layer a facet was last used in.
    tbb::enumerable_thread_specific<std::vector<int>> used([this]() { return std::vector<int>(m_facets.size(), -1); });
    tbb::parallel_for(tbb::blocked_range<size_t>(0, num_layers), [this, &starts, &cut, &used](const tbb::blocked_range<size_t> &range) {
        std::vector<int>  &done = used.local();
        std::vector<Vec2f> points;
        std::vector<int>   facets;
        for (size_t layer = range.begin(); layer < range.end(); ++ layer) {
            const double z = layer_z(layer);
            // The side where the outline enters a facet: from above to below, the part is on the left of the outline then.
            auto entry = [this, z](int f) {
                for (int i = 0; i < 3; ++ i)
                    if (vertex(f, i).z() > z && vertex(f, (i + 1) % 3).z() <= z)
                        return i;
                return -1;
            };
            for (size_t k = starts[layer]; k < starts[layer + 1]; ++ k) {
                const int first = cut[k];
                if (done[first] == int(layer) || entry(first) < 0)
                    continue;
                points.clear();
                facets.clear();
                bool closed = false;
                for (int f = first; f >= 0 && done[f] != int(layer);) {
                    done[f] = int(layer);
                    const int i = entry(f);
                    if (i < 0)
                        break;
                    const Vec3d a = vertex(f, i), b = vertex(f, (i + 1) % 3);
                    points.emplace_back((a + (b - a) * ((a.z() - z) / (a.z() - b.z()))).head<2>().cast<float>());
                    facets.push_back(f);
                    // Out over the side from below to above.
                    int exit = -1;
                    for (int j = 0; j < 3; ++ j)
                        if (vertex(f, j).z() <= z && vertex(f, (j + 1) % 3).z() > z)
                            exit = j;
                    f      = exit < 0 ? -1 : m_neighbors[f][exit];
                    closed = f == first;
                }
                // Not at the holes of a broken mesh.
                if (closed)
                    find_roundings(points, facets, m_roundings[layer]);
            }
        }
    });
}

double WallLines::extend(Line &line, const Vec2f &direction, bool up) const
{
    static constexpr double MaxLength = 15.;
    // In the vertical plane through the end that faces the way the middle does, as straight_line().
    const Vec3d end = up ? line.back().point : line.front().point;
    const Vec2d across(- direction.y(), direction.x());
    auto normal = [this](int f) { return Vec3d((vertex(f, 1) - vertex(f, 0)).cross(vertex(f, 2) - vertex(f, 0)).normalized()); };
    Vec3d  at     = end;
    int    f      = up ? line.back().facet : line.front().facet;
    int    enter  = -1;
    double length = 0.;
    for (size_t guard = 0; guard < m_facets.size() && length < MaxLength; ++ guard) {
        int   exit = -1;
        Vec3d exit_point;
        for (int i = 0; i < 3; ++ i) {
            if (i == enter)
                continue;
            const Vec3d  a = vertex(f, i), b = vertex(f, (i + 1) % 3);
            const double da = across.dot((a - end).head<2>()), db = across.dot((b - end).head<2>());
            if ((da >= 0.) == (db >= 0.))
                continue;
            if (const Vec3d p = a + (b - a) * (da / (da - db)); exit < 0 || (p.z() > exit_point.z()) == up) {
                exit       = i;
                exit_point = p;
            }
        }
        if (exit < 0)
            break;
        const Vec3d  d = exit_point - at;
        const double l = d.norm();
        if (l > 1e-6) {
            if ((up ? d.z() : - d.z()) <= 0.005 * l)
                break;
            length += l;
            at      = exit_point;
            if (up) {
                line.back().facet = f;
                line.push_back({ at, f });
            } else
                line.insert(line.begin(), { at, f });
        }
        const int g = m_neighbors[f][exit];
        // Not up the wall it ends at.
        if (g < 0 || normal(f).dot(normal(g)) < 0.866)
            break;
        enter = shared_side(g, f);
        if (enter < 0)
            break;
        f = g;
    }
    return length;
}

std::optional<WallLines::Rounding> WallLines::rounding(int facet, const Vec3d &point, double max_distance, double corner_angle) const
{
    if (m_roundings.empty())
        return {};
    const int num_layers = int(m_roundings.size());
    const int layer      = std::clamp(int(std::floor((point.z() - m_z_min) / m_layer_step)), 0, num_layers - 1);

    struct Found { int layer; const RoundingCut *cut; Vec3d middle; };
    auto found = [this](int l, const RoundingCut &cut) { int f; return Found{ l, &cut, cut.at(cut.middle, layer_z(l), f) }; };
    // From layer to layer: the nearest one to where it should go on, facing about the same way.
    auto follow = [this, num_layers, &found](const Found &from, const std::optional<Vec3d> &slope_from, int up) {
        std::vector<Found> out{ from };
        // Per layer.
        std::optional<Vec2d> move;
        if (slope_from)
            move = (from.middle - *slope_from).head<2>();
        for (int skipped = 0, l = from.layer + up; l >= 0 && l < num_layers && skipped < 3; l += up) {
            const Found &last     = out.back();
            const double steps    = std::abs(l - last.layer);
            const Vec2d  expected = last.middle.head<2>() + (move ? Vec2d(*move * steps) : Vec2d(Vec2d::Zero()));
            double       nearest  = move ? 0.3 + 0.5 * move->norm() * steps : 1.5;
            std::optional<Found> best;
            for (const RoundingCut &cut : m_roundings[l]) {
                if (last.cut->direction.dot(cut.direction) < 0.866f || last.cut->turn * cut.turn <= 0.f ||
                    cut.width > 2.f * last.cut->width + 0.5f || last.cut->width > 2.f * cut.width + 0.5f)
                    continue;
                const Found  next = found(l, cut);
                if (const double d = (next.middle.head<2>() - expected).norm(); d < nearest) {
                    nearest = d;
                    best    = next;
                }
            }
            if (best) {
                move    = (best->middle - last.middle).head<2>() / steps;
                skipped = 0;
                out.push_back(*best);
            } else
                ++ skipped;
        }
        return out;
    };

    // The ones near the point at its height: the one it is on, else the nearest.
    std::vector<Found> best;
    double             best_distance = 0.;
    double             best_offset   = 0.;
    size_t             best_at       = 0;
    bool               best_hit      = false;
    for (int l = std::max(0, layer - 1); l <= std::min(num_layers - 1, layer + 1); ++ l)
        for (const RoundingCut &cut : m_roundings[l]) {
            if (std::abs(cut.turn) <= corner_angle)
                continue;
            const Found start = found(l, cut);
            // How far from its middle along the outline the point is.
            double offset = 0., nearest = std::numeric_limits<double>::max(), at = 0.;
            for (size_t i = 0; i < cut.facets.size(); ++ i) {
                const Vec2d  a = cut.points[i].cast<double>(), v = cut.points[i + 1].cast<double>() - a, p = point.head<2>() - a;
                const double l2 = v.squaredNorm(), t = l2 > 0. ? std::clamp(p.dot(v) / l2, 0., 1.) : 0.;
                if (const double d = (p - t * v).norm(); d < nearest) {
                    nearest = d;
                    offset  = at + t * std::sqrt(l2) - cut.middle;
                }
                at += std::sqrt(l2);
            }
            const bool hit = std::find(cut.facets.begin(), cut.facets.end(), facet) != cut.facets.end();
            // Farther at a flat slope, where a layer is wide.
            if (! hit && nearest > max_distance + 2.)
                continue;
            std::vector<Found> up = follow(start, {}, 1);
            std::vector<Found> all = follow(start, up.size() > 1 && up[1].layer == l + 1 ? std::make_optional(up[1].middle) : std::nullopt, -1);
            std::reverse(all.begin(), all.end());
            const size_t start_at = all.size() - 1;
            all.insert(all.end(), up.begin() + 1, up.end());
            if (all.size() < 2)
                continue;
            // To its middle, and to its edges for how near it is.
            double distance = std::numeric_limits<double>::max(), to_edge = distance;
            for (size_t i = start_at < 3 ? 0 : start_at - 3; i + 1 < all.size() && i < start_at + 3; ++ i) {
                distance = std::min(distance, distance_to_segment(point, all[i].middle, all[i + 1].middle));
                for (bool last : { false, true }) {
                    auto edge = [this, last](const Found &f) {
                        const Vec2f &e = last ? f.cut->points.back() : f.cut->points.front();
                        return Vec3d(e.x(), e.y(), layer_z(f.layer));
                    };
                    to_edge = std::min(to_edge, distance_to_segment(point, edge(all[i]), edge(all[i + 1])));
                }
            }
            if (! hit && std::min(distance, to_edge) > max_distance)
                continue;
            if (best.empty() || std::make_pair(! hit, distance) < std::make_pair(! best_hit, best_distance)) {
                best          = std::move(all);
                best_distance = distance;
                best_offset   = offset;
                best_at       = start_at;
                best_hit      = hit;
            }
        }
    if (best.empty())
        return {};

    Rounding out;
    out.distance = best_distance;
    out.width    = best[best_at].cut->width;
    std::unordered_set<int> inside;
    for (const Found &cut : best) {
        const double z = layer_z(cut.layer);
        int          f = -1;
        const Vec3d  middle = cut.cut->at(cut.cut->middle, z, f);
        out.middle.push_back({ middle, f });
        const Vec3d  through = cut.cut->at(std::clamp(cut.cut->middle + best_offset, 0., double(cut.cut->width)), z, f);
        out.through.push_back({ through, f });
        inside.insert(cut.cut->facets.begin(), cut.cut->facets.end());
    }
    // The facets too low to be cut by a layer, between the others.
    std::vector<int> queue(inside.begin(), inside.end());
    for (size_t k = 0; k < queue.size(); ++ k)
        for (int g : m_neighbors[queue[k]]) {
            if (g < 0 || is_flat(g) || inside.count(g) > 0)
                continue;
            auto [z0, z1] = std::minmax({ vertex(g, 0).z(), vertex(g, 1).z(), vertex(g, 2).z() });
            if (std::floor((z0 - m_z_min) / m_layer_step - 0.5) != std::floor((z1 - m_z_min) / m_layer_step - 0.5))
                continue;
            int around = 0;
            for (int h : m_neighbors[g])
                around += h >= 0 && inside.count(h) > 0;
            if (around > 1) {
                inside.insert(g);
                queue.push_back(g);
            }
        }
    // Beyond the last layers.
    for (bool up : { false, true }) {
        const Found &last   = up ? best.back() : best.front();
        const double length = extend(out.middle, last.cut->direction, up);
        if (length < m_layer_step)
            continue;
        // The facets that go on smoothly from the ones of the last layer, not the walls beside them.
        auto normal = [this](int f) { return Vec3d((vertex(f, 1) - vertex(f, 0)).cross(vertex(f, 2) - vertex(f, 0)).normalized()); };
        const double     z = layer_z(last.layer);
        std::vector<int> next(last.cut->facets);
        for (size_t k = 0; k < next.size(); ++ k)
            for (int g : m_neighbors[next[k]]) {
                if (g < 0 || inside.count(g) > 0)
                    continue;
                const Vec3d  n = normal(g), a = vertex(g, 0), b = vertex(g, 1), c = vertex(g, 2);
                const double h = n.head<2>().norm();
                if (h < 0.01 || std::abs(n.z()) < 0.1 || n.dot(normal(next[k])) < 0.94 ||
                    (up ? std::max({ a.z(), b.z(), c.z() }) <= z : std::min({ a.z(), b.z(), c.z() }) >= z) ||
                    (((a + b + c) / 3. - last.middle).head<2>()).norm() > length + 1.)
                    continue;
                inside.insert(g);
                next.push_back(g);
                queue.push_back(g);
            }
    }
    std::sort(queue.begin(), queue.end());
    out.facets = std::move(queue);
    out.hit    = inside.count(facet) > 0;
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

std::vector<int> WallLines::flat_side(int facet, const Vec3d &point, double min_width) const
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
            // At the height of the point: a narrow strip up a leaning edge is not wide.
            const Vec3d a = vertex(f, i), b = vertex(f, (i + 1) % 3);
            if ((a.z() > point.z()) != (b.z() > point.z())) {
                const double x = across.dot((a + (b - a) * ((point.z() - a.z()) / (b.z() - a.z()))).head<2>());
                from = std::min(from, x);
                to   = std::max(to, x);
            }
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
