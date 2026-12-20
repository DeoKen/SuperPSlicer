///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
///|/
#ifndef slic3r_FillFermatSpiral_hpp_
#define slic3r_FillFermatSpiral_hpp_

#include <vector>

#include "FillBase.hpp"

namespace Slic3r {

// Fork: solid infill as a connected Fermat spiral. The loops of a concentric infill are joined into a single line, which winds
// in to the middle over every second loop and back out over the others. Where the loops don't fit, the rest is filled with
// short lines of matching width.
class FillFermatSpiral : public Fill
{
public:
    Fill* clone() const override { return new FillFermatSpiral(*this); }
    ~FillFermatSpiral() override = default;

    Polylines fill_surface(const Surface *surface, const FillParams &params) override;
    bool is_self_crossing() override { return false; }
    bool no_sort() const override { return true; }
    const std::vector<coordf_t>* polyline_spacings() const override { return &m_polyline_spacings; }

private:
    std::vector<coordf_t> m_polyline_spacings;
};

} // namespace Slic3r

#endif // slic3r_FillFermatSpiral_hpp_
