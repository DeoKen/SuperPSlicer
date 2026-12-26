#include "CalibrationGroupOrder.hpp"

#include <algorithm>
#include <limits>
#include <map>

#include "../BoundingBox.hpp"
#include "../Print.hpp"

namespace Slic3r::GCode {

// Centre of an island without perimeters: printed after the others.
static const Vec2d no_center(std::numeric_limits<double>::max(), 0.);

static bool has_perimeters(const Vec2d &center) { return center.x() != no_center.x(); }

static int calibration_group(const InstanceToPrint &instance, const ExtrusionOrder::NormalExtrusions &extrusions)
{
    const int group = instance.print_object.config().calibration_print_group.value;
    return group > 0 && extrusions.support_extrusions.empty() ? group : 0;
}

std::vector<std::vector<std::size_t>> calibration_groups(const std::vector<InstanceToPrint>                &instances,
                                                         const std::vector<ExtrusionOrder::NormalExtrusions> &extrusions)
{
    std::vector<std::vector<std::size_t>> groups;
    std::map<int, std::size_t>            group_index;
    for (std::size_t i = 0; i < instances.size(); ++ i)
        if (const int group = calibration_group(instances[i], extrusions[i]); group > 0) {
            auto [it, inserted] = group_index.emplace(group, groups.size());
            if (inserted)
                groups.emplace_back();
            groups[it->second].push_back(i);
        }
    groups.erase(std::remove_if(groups.begin(), groups.end(), [](const std::vector<std::size_t> &members) { return members.size() < 2; }),
                 groups.end());
    return groups;
}

// Centre of the perimeters of an island, bed coordinates.
static Vec2d island_center(const ExtrusionOrder::SliceExtrusions &slice, const Point &instance_offset)
{
    BoundingBox bbox;
    for (const ExtrusionOrder::IslandExtrusions &island : slice.common_extrusions)
        for (const ExtrusionOrder::Perimeter &perimeter : island.perimeters)
            for (const SmoothPathElement &element : perimeter.smooth_path)
                for (const Geometry::ArcWelder::Segment &segment : element.path)
                    bbox.merge(segment.point);
    return bbox.defined ? Vec2d(bbox.center().cast<double>() + instance_offset.cast<double>()) : no_center;
}

// The islands with perimeters along the axis they spread on, then those without.
static std::vector<std::size_t> islands_in_a_row(const std::vector<Vec2d> &centers)
{
    std::vector<std::size_t> row;
    BoundingBoxf             row_box;
    for (std::size_t s = 0; s < centers.size(); ++ s)
        if (has_perimeters(centers[s])) {
            row.push_back(s);
            row_box.merge(centers[s]);
        }
    const int axis  = row_box.defined && row_box.size().x() > row_box.size().y() ? 0 : 1;
    const int other = 1 - axis;
    std::sort(row.begin(), row.end(), [&centers, axis, other](std::size_t a, std::size_t b) {
        const Vec2d &pa = centers[a], &pb = centers[b];
        return pa[axis] < pb[axis] || (pa[axis] == pb[axis] && pa[other] < pb[other]);
    });
    for (std::size_t s = 0; s < centers.size(); ++ s)
        if (! has_perimeters(centers[s]))
            row.push_back(s);
    return row;
}

// The island not used yet nearest to a point, or size_t(-1).
static std::size_t nearest_island(const std::vector<Vec2d> &centers, const std::vector<bool> &used, const Vec2d &point)
{
    std::size_t best    = std::size_t(-1);
    double      best_d2 = std::numeric_limits<double>::max();
    for (std::size_t t = 0; t < centers.size(); ++ t)
        if (! used[t]) {
            const double d2 = (centers[t] - point).squaredNorm();
            if (d2 < best_d2) {
                best_d2 = d2;
                best    = t;
            }
        }
    return best;
}

std::vector<std::pair<std::size_t, std::size_t>> calibration_group_order(const std::vector<std::size_t>                    &members,
                                                                         const std::vector<ExtrusionOrder::NormalExtrusions> &extrusions)
{
    std::vector<std::vector<Vec2d>> centers(members.size());
    std::vector<std::vector<bool>>  used(members.size());
    for (std::size_t m = 0; m < members.size(); ++ m) {
        const ExtrusionOrder::NormalExtrusions &member = extrusions[members[m]];
        for (const ExtrusionOrder::SliceExtrusions &slice : member.slices_extrusions)
            centers[m].push_back(island_center(slice, member.instance_offset));
        used[m].assign(centers[m].size(), false);
    }

    std::vector<std::pair<std::size_t, std::size_t>> order;
    for (const std::size_t s : islands_in_a_row(centers.front())) {
        used.front()[s] = true;
        order.emplace_back(0, s);
        for (std::size_t m = 1; m < members.size(); ++ m)
            if (const std::size_t t = nearest_island(centers[m], used[m], centers.front()[s]); t != std::size_t(-1)) {
                used[m][t] = true;
                order.emplace_back(m, t);
            }
    }
    // Islands of the other instances left over.
    for (std::size_t m = 1; m < members.size(); ++ m)
        for (std::size_t t = 0; t < centers[m].size(); ++ t)
            if (! used[m][t])
                order.emplace_back(m, t);
    return order;
}

} // namespace Slic3r::GCode
