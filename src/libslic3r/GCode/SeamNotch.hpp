#ifndef slic3r_GCode_SeamNotch_hpp_
#define slic3r_GCode_SeamNotch_hpp_

#include <cstddef>
#include <optional>

#include "SmoothPath.hpp"

namespace Slic3r {

class ExtrusionLoop;
class FullPrintConfig;

namespace GCode {

// Seam notch, ported from SuperSlicer (seam_notch_all, seam_notch_inner, seam_notch_outer, seam_notch_angle):
// the start and the end of an external perimeter loop are moved a bit inside the part, into a small cavity, to hide the
// bulge of the seam. The first and the last 2 * notch of the loop are replaced by short segments curving in from / out to
// a point one notch deep, with a reduced flow. Returns the number of path elements inserted before the original start
// (to shift the wipe offset), nothing if no notch applies to this loop.
std::optional<size_t> seam_notch(SmoothPath &path, const ExtrusionLoop &loop, const FullPrintConfig &config);

} // namespace GCode
} // namespace Slic3r

#endif // slic3r_GCode_SeamNotch_hpp_
