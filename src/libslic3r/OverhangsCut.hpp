#ifndef slic3r_OverhangsCut_hpp_
#define slic3r_OverhangsCut_hpp_

#include "ExPolygon.hpp"

namespace Slic3r {

// The same outlines in the same order with the same first points whatever the order of the input: the layers come out of
// the parallel slicing in an order that changes from run to run, the clipper results of the cut followed it, and the
// G-code changed between two exports of the same plate (the stock slices don't go through clipper here).
void overhangs_cut_canonical(ExPolygons &expolygons);

} // namespace Slic3r

#endif // slic3r_OverhangsCut_hpp_
