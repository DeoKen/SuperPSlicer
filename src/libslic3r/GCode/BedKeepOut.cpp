#include "BedKeepOut.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>
#include <boost/algorithm/string.hpp>

#include "../ClipperUtils.hpp"
#include "../Exception.hpp"
#include "../ExtrusionEntityCollection.hpp"
#include "../Geometry.hpp"
#include "../I18N.hpp"
#include "../Layer.hpp"
#include "../Print.hpp"
#include "../format.hpp"

namespace Slic3r {

static constexpr double EPS = 1e-9;
// Detour turning points are placed this far outside the zone corners, so that a detour never runs exactly on a boundary.
static constexpr double CORNER_MARGIN = 0.05;

bool BedKeepOut::parse(const std::string &text, std::vector<BoundingBoxf> &zones, std::string *error)
{
    zones.clear();
    std::vector<std::string> items;
    boost::split(items, text, boost::is_any_of(";"));
    for (std::string item : items) {
        boost::trim(item);
        if (item.empty())
            continue;
        std::vector<std::string> nums;
        boost::split(nums, item, boost::is_any_of(","));
        double v[4];
        bool   ok = nums.size() == 4;
        for (size_t i = 0; ok && i < 4; ++ i) {
            std::string n = boost::trim_copy(nums[i]);
            char *end = nullptr;
            v[i] = std::strtod(n.c_str(), &end);
            // Finite only: "inf" / "nan" are parsed by strtod but are not coordinates.
            ok = ! n.empty() && end != nullptr && *end == 0 && std::isfinite(v[i]);
        }
        if (! ok || v[2] <= v[0] || v[3] <= v[1]) {
            if (error)
                *error = "Invalid bed keep-out zone \"" + item + "\", expected x0,y0,x1,y1 with x1 > x0 and y1 > y0";
            zones.clear();
            return false;
        }
        zones.emplace_back(Vec2d(v[0], v[1]), Vec2d(v[2], v[3]));
    }
    return true;
}

std::vector<BoundingBoxf> BedKeepOut::parse(const std::string &text)
{
    std::vector<BoundingBoxf> zones;
    parse(text, zones);
    return zones;
}

// Liang-Barsky: true when the segment p-q passes through the interior of the box.
static bool segment_hits(const Vec2d &p, const Vec2d &q, const BoundingBoxf &z)
{
    const double dx = q.x() - p.x(), dy = q.y() - p.y();
    double t0 = 0., t1 = 1.;
    const double num[4] = { -dx, dx, -dy, dy };
    const double den[4] = { p.x() - z.min.x(), z.max.x() - p.x(), p.y() - z.min.y(), z.max.y() - p.y() };
    for (int i = 0; i < 4; ++ i) {
        if (std::abs(num[i]) < EPS) {
            // Parallel to this edge: outside or on the edge line means no interior crossing.
            if (den[i] <= EPS)
                return false;
        } else {
            const double r = den[i] / num[i];
            if (num[i] < 0.) {
                if (r > t1) return false;
                t0 = std::max(t0, r);
            } else {
                if (r < t0) return false;
                t1 = std::min(t1, r);
            }
        }
    }
    if (t1 - t0 <= EPS)
        return false;
    // The clipped part must be strictly inside, not just along an edge.
    const Vec2d m = p + (q - p) * (0.5 * (t0 + t1));
    return m.x() > z.min.x() + EPS && m.x() < z.max.x() - EPS && m.y() > z.min.y() + EPS && m.y() < z.max.y() - EPS;
}

static bool point_inside(const Vec2d &p, const BoundingBoxf &z)
{
    return p.x() > z.min.x() + EPS && p.x() < z.max.x() - EPS && p.y() > z.min.y() + EPS && p.y() < z.max.y() - EPS;
}

static Vec2d to_mm(const Point &p) { return unscaled<double>(p); }

void BedKeepOut::init(const std::vector<BoundingBoxf> &zones, const BoundingBoxf &bed)
{
    m_zones.clear();
    m_corners.clear();
    m_bed = bed;
    m_obstacles.clear();
    m_obstacle_corners.clear();
    for (const BoundingBoxf &z : zones)
        m_zones.emplace_back(z.min - Vec2d(CLEARANCE, CLEARANCE), z.max + Vec2d(CLEARANCE, CLEARANCE));
    for (const BoundingBoxf &z : m_zones)
        for (const Vec2d &c : { Vec2d(z.min.x() - CORNER_MARGIN, z.min.y() - CORNER_MARGIN), Vec2d(z.max.x() + CORNER_MARGIN, z.min.y() - CORNER_MARGIN),
                                Vec2d(z.max.x() + CORNER_MARGIN, z.max.y() + CORNER_MARGIN), Vec2d(z.min.x() - CORNER_MARGIN, z.max.y() + CORNER_MARGIN) })
            if (bed.contains(c) && ! this->contains(c))
                m_corners.emplace_back(c);
}

bool BedKeepOut::crosses(const Vec2d &a, const Vec2d &b) const
{
    for (const BoundingBoxf &z : m_zones)
        if (segment_hits(a, b, z))
            return true;
    return false;
}

bool BedKeepOut::contains(const Vec2d &p) const
{
    for (const BoundingBoxf &z : m_zones)
        if (point_inside(p, z))
            return true;
    return false;
}

bool BedKeepOut::intersects(const Polyline &polyline, const Point &offset) const
{
    if (m_zones.empty() || polyline.empty())
        return false;
    if (polyline.size() == 1)
        return this->contains(to_mm(polyline.front() + offset));
    Vec2d prev = to_mm(polyline.points.front() + offset);
    for (size_t i = 1; i < polyline.size(); ++ i) {
        const Vec2d next = to_mm(polyline.points[i] + offset);
        if (this->crosses(prev, next))
            return true;
        prev = next;
    }
    return false;
}

bool BedKeepOut::intersects(const ExPolygons &expolygons) const
{
    for (const BoundingBoxf &z : m_zones) {
        const BoundingBox zs(Point::new_scale(z.min.x(), z.min.y()), Point::new_scale(z.max.x(), z.max.y()));
        Polygons zone { Polygon { zs.min, Point(zs.max.x(), zs.min.y()), zs.max, Point(zs.min.x(), zs.max.y()) } };
        for (const ExPolygon &expoly : expolygons)
            // Cheap reject first, the exact test only for areas near the zone.
            if (get_extents(expoly.contour).overlap(zs) && ! intersection_ex(expoly, zone).empty())
                return true;
    }
    return false;
}

void BedKeepOut::set_obstacles(const std::vector<BoundingBoxf> &obstacles)
{
    m_obstacles.clear();
    m_obstacle_corners.clear();
    if (m_zones.empty())
        return;
    for (const BoundingBoxf &o : obstacles)
        m_obstacles.emplace_back(o.min - Vec2d(CLEARANCE, CLEARANCE), o.max + Vec2d(CLEARANCE, CLEARANCE));
    for (const BoundingBoxf &o : m_obstacles)
        for (const Vec2d &c : { Vec2d(o.min.x() - CORNER_MARGIN, o.min.y() - CORNER_MARGIN), Vec2d(o.max.x() + CORNER_MARGIN, o.min.y() - CORNER_MARGIN),
                                Vec2d(o.max.x() + CORNER_MARGIN, o.max.y() + CORNER_MARGIN), Vec2d(o.min.x() - CORNER_MARGIN, o.max.y() + CORNER_MARGIN) })
            if (m_bed.contains(c) && ! this->contains(c))
                m_obstacle_corners.emplace_back(c);
}

bool BedKeepOut::shortest_path(const Vec2d &start, const Vec2d &end, const std::vector<Vec2d> &corners,
                               const std::vector<const BoundingBoxf*> &obstacles, std::vector<Vec2d> &via) const
{
    // Shortest path in the visibility graph of start, end and the corners (Dijkstra). There are only a few
    // zones, so the graph has a handful of nodes, and this only runs for the rare travels that hit a zone.
    auto blocked = [this, &obstacles](const Vec2d &a, const Vec2d &b) {
        if (this->crosses(a, b))
            return true;
        for (const BoundingBoxf *o : obstacles)
            if (segment_hits(a, b, *o))
                return true;
        return false;
    };
    std::vector<Vec2d> nodes;
    nodes.reserve(corners.size() + 2);
    nodes.emplace_back(start);
    nodes.emplace_back(end);
    for (const Vec2d &c : corners) {
        bool inside = false;
        for (const BoundingBoxf *o : obstacles)
            if (point_inside(c, *o))
                inside = true;
        if (! inside)
            nodes.emplace_back(c);
    }
    const size_t n = nodes.size();
    std::vector<double> dist(n, std::numeric_limits<double>::infinity());
    std::vector<size_t> prev(n, size_t(-1));
    std::vector<bool>   done(n, false);
    dist[0] = 0.;
    for (;;) {
        size_t u = size_t(-1);
        for (size_t i = 0; i < n; ++ i)
            if (! done[i] && (u == size_t(-1) || dist[i] < dist[u]))
                u = i;
        if (u == size_t(-1) || std::isinf(dist[u]) || u == 1)
            break;
        done[u] = true;
        for (size_t v = 0; v < n; ++ v)
            if (! done[v] && v != u) {
                const double d = dist[u] + (nodes[v] - nodes[u]).norm();
                if (d < dist[v] && ! blocked(nodes[u], nodes[v])) {
                    dist[v] = d;
                    prev[v] = u;
                }
            }
    }
    if (std::isinf(dist[1]))
        return false;
    std::vector<Vec2d> path;
    for (size_t v = prev[1]; v != 0; v = prev[v])
        path.emplace_back(nodes[v]);
    via.insert(via.end(), path.rbegin(), path.rend());
    return true;
}

bool BedKeepOut::reroute_segment(const Vec2d &start, const Vec2d &end, std::vector<Vec2d> &via) const
{
    // First around the printed parts too, except the ones the travel starts or ends in (it has to leave / enter them).
    if (! m_obstacles.empty()) {
        std::vector<const BoundingBoxf*> obstacles;
        for (const BoundingBoxf &o : m_obstacles)
            if (! point_inside(start, o) && ! point_inside(end, o))
                obstacles.emplace_back(&o);
        if (! obstacles.empty()) {
            std::vector<Vec2d> corners = m_corners;
            corners.insert(corners.end(), m_obstacle_corners.begin(), m_obstacle_corners.end());
            if (this->shortest_path(start, end, corners, obstacles, via))
                return true;
        }
    }
    // Around the zones only: crossing a part is better than no way at all.
    return this->shortest_path(start, end, m_corners, {}, via);
}

bool BedKeepOut::reroute(const Polyline &in, Polyline &out) const
{
    out.points.clear();
    if (in.empty())
        return true;
    out.points.reserve(in.points.size() + 4);
    out.points.emplace_back(in.points.front());
    std::vector<Vec2d> via;
    for (size_t i = 1; i < in.points.size(); ++ i) {
        const Vec2d a = to_mm(in.points[i - 1]);
        const Vec2d b = to_mm(in.points[i]);
        // A move starting inside a zone gets the toolhead out of it: blocking it would trap it there.
        if (this->crosses(a, b) && ! this->contains(a)) {
            via.clear();
            if (! this->reroute_segment(a, b, via))
                return false;
            for (const Vec2d &w : via)
                out.points.emplace_back(Point::new_scale(w.x(), w.y()));
        }
        out.points.emplace_back(in.points[i]);
    }
    return true;
}

// Track the last absolute XY position a custom G-code moves the toolhead to. Relative moves (G91) make it unknown.
void update_last_xy_from_custom_gcode(const std::string &gcode, std::optional<Vec2d> &last_xy)
{
    bool relative = false;
    std::istringstream in(gcode);
    std::string line;
    while (std::getline(in, line)) {
        const std::string code = boost::trim_copy(line.substr(0, line.find(';')));
        if (code.empty())
            continue;
        if (boost::istarts_with(code, "G91") && (code.size() == 3 || ! std::isdigit(code[3]))) {
            relative = true;
            last_xy.reset();
        } else if (boost::istarts_with(code, "G90") && (code.size() == 3 || ! std::isdigit(code[3]))) {
            relative = false;
        } else if (! relative && (boost::istarts_with(code, "G0") || boost::istarts_with(code, "G1") ||
                                  boost::istarts_with(code, "G2") || boost::istarts_with(code, "G3")) &&
                   (code.size() == 2 || code[2] == ' ')) {
            std::optional<double> x, y;
            std::istringstream words(code.substr(2));
            std::string word;
            while (words >> word)
                if (word.size() > 1 && (word[0] == 'X' || word[0] == 'x'))
                    x = std::atof(word.c_str() + 1);
                else if (word.size() > 1 && (word[0] == 'Y' || word[0] == 'y'))
                    y = std::atof(word.c_str() + 1);
            if (x || y) {
                if (! last_xy && ! (x && y))
                    continue;   // only one axis of an unknown position
                Vec2d p = last_xy ? *last_xy : Vec2d::Zero();
                if (x) p.x() = *x;
                if (y) p.y() = *y;
                last_xy = p;
            }
        }
    }
}

// Refuse the job when something has to be printed inside a bed keep-out zone: extrusions cannot be rerouted.
// Tests what is actually printed (layer outlines, support, skirt, brim, wipe tower), not convex hulls.
void check_bed_keep_out(const Print &print, const BedKeepOut &keep_out)
{
    auto refuse = [](const std::string &what) {
        throw Slic3r::SlicingError(Slic3r::format(_u8L("%1% reaches into a bed keep-out zone and cannot be printed. "
                                               "Move it away from the zone or check \"Bed keep-out zones\" in the printer settings."), what));
    };
    auto intersects = [&keep_out](const ExtrusionEntityCollection &collection, const Point &shift) {
        for (const ExtrusionEntity *ee : collection.flatten().entities)
            if (keep_out.intersects(ee->as_polyline(), shift))
                return true;
        return false;
    };
    // Scaled zones for the cheap bounding box rejects. Support and its base may extend past the object's bounding box.
    const coord_t margin = scaled<coord_t>(10.);
    std::vector<BoundingBox> zones;
    for (const BoundingBoxf &z : keep_out.zones())
        zones.emplace_back(Point::new_scale(z.min.x(), z.min.y()), Point::new_scale(z.max.x(), z.max.y()));
    auto near_zone = [&zones](const BoundingBox &bbox) {
        for (const BoundingBox &z : zones)
            if (z.overlap(bbox))
                return true;
        return false;
    };

    for (const PrintObject *object : print.objects())
        for (const PrintInstance &instance : object->instances()) {
            BoundingBox bbox = object->bounding_box();
            bbox.translate(instance.shift);
            bbox.offset(margin);
            if (! near_zone(bbox))
                continue;
            const std::string name = object->model_object()->name;
            for (const Layer *layer : object->layers()) {
                BoundingBox layer_bbox = get_extents(layer->lslices);
                if (! layer_bbox.defined)
                    continue;
                layer_bbox.translate(instance.shift);
                if (near_zone(layer_bbox)) {
                    ExPolygons slices = layer->lslices;
                    for (ExPolygon &expoly : slices)
                        expoly.translate(instance.shift);
                    if (keep_out.intersects(slices))
                        refuse(Slic3r::format(_u8L("Object \"%1%\""), name));
                }
            }
            for (const SupportLayer *layer : object->support_layers())
                if (intersects(layer->support_fills, instance.shift))
                    refuse(Slic3r::format(_u8L("The support of object \"%1%\""), name));
        }
    // Skirt and brim are in bed coordinates.
    if (intersects(print.skirt(), Point(0, 0)))
        refuse(_u8L("The skirt"));
    if (intersects(print.brim(), Point(0, 0)))
        refuse(_u8L("The brim"));
    if (print.has_wipe_tower()) {
        const WipeTowerData &wt = print.wipe_tower_data();
        const double b = wt.brim_width;
        Polygon footprint { Point::new_scale(-b, -b), Point::new_scale(wt.width + b, -b),
                            Point::new_scale(wt.width + b, wt.depth + b), Point::new_scale(-b, wt.depth + b) };
        footprint.rotate(Geometry::deg2rad(wt.rotation_angle));
        footprint.translate(Point::new_scale(wt.position.x(), wt.position.y()));
        if (keep_out.intersects(ExPolygons{ ExPolygon(footprint) }))
            refuse(_u8L("The wipe tower"));
    }
}

} // namespace Slic3r
