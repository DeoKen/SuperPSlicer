#ifndef slic3r_GCode_CalibrationGroupOrder_hpp_
#define slic3r_GCode_CalibrationGroupOrder_hpp_

// Print order of a calibration print group (calibration_print_group): the walls of a pressure calibration test, one
// object per wall, printed island by island so that the walls of each chevron print together (Ellis' and OrcaSlicer's
// order). Doc: "Fork features.md", section 45.

#include <cstddef>
#include <utility>
#include <vector>

#include "ExtrusionOrder.hpp"

namespace Slic3r::GCode {

// The calibration print groups of a layer, each with the indices of its instances in increasing order, in the order of
// their first instance. Groups of a single instance and instances with support are left out: they print as usual.
std::vector<std::vector<std::size_t>> calibration_groups(const std::vector<InstanceToPrint>                &instances,
                                                         const std::vector<ExtrusionOrder::NormalExtrusions> &extrusions);

// Print order of the islands of a group: each island of the first instance, then the nearest island of each other
// instance. The islands of the first instance are taken in a row along the axis they spread on, the same direction on
// every layer: PrusaSlicer's island order skipped chevrons and came back, and alternating the direction per layer would
// give the chevrons at the ends uneven cooling times. Returns (instance, island) pairs, the instance as an index into
// `members`.
std::vector<std::pair<std::size_t, std::size_t>> calibration_group_order(const std::vector<std::size_t>                    &members,
                                                                         const std::vector<ExtrusionOrder::NormalExtrusions> &extrusions);

} // namespace Slic3r::GCode

#endif // slic3r_GCode_CalibrationGroupOrder_hpp_
