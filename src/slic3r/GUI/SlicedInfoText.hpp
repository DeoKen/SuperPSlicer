#ifndef slic3r_SlicedInfoText_hpp_
#define slic3r_SlicedInfoText_hpp_

// Fork: the texts of "Sliced Info" in the sidebar for what changed since the last slice, and for the time and filament per part.

#include <map>
#include <set>
#include <vector>

#include <wx/string.h>

#include "libslic3r/ObjectID.hpp"

namespace Slic3r {

struct PrintStatistics;

namespace GUI {

// The totals of a slice, to compare the next one with it.
struct SliceTotals
{
    unsigned int       id { 0 };        // of the G-code, every slice makes one with a new id. 0: no slice yet
    std::set<ObjectID> objects;         // on the bed
    double             time { 0. };     // s
    double             weight { 0. };   // g, 0 if the filament has no density
    double             filament { 0. }; // mm
    double             cost { 0. };

    SliceTotals() = default;
    SliceTotals(unsigned int id, std::set<ObjectID> objects, const PrintStatistics& statistics);
};

// The last two slices of every bed.
class SliceHistory
{
public:
    // Showing the same slice again, for example after exporting it, changes nothing.
    void                set(size_t bed, const SliceTotals& slice);
    // The slice before the current one of the bed. nullptr if there is none, or if it had none of the objects: another project.
    const SliceTotals*  previous(size_t bed) const;

private:
    struct Slices { SliceTotals previous, current; };
    std::map<size_t, Slices> m_beds;
};

// "+17m, +6.00 g", "no change"
wxString slice_change_text(const SliceTotals& previous, const SliceTotals& current);
// Both slices with all their numbers.
wxString slice_change_tooltip(const SliceTotals& previous, const SliceTotals& current);

// Time and filament of the parts, a line per object with all its copies. The lines add up to the total: the last one is for what
// belongs to no part. Empty if the plate has only one part or if they were not counted, see PrintStatistics::parts.
struct PartLine
{
    wxString name;      // "Clip", "3 x Clip"
    wxString time;
    wxString filament;  // without the unit: g, m without a density
    wxString tooltip;   // all the numbers, also of the single copies
};
// max_objects: the ones that take the least time are put together to one line, if there are more.
std::vector<PartLine> part_lines(const PrintStatistics& statistics, size_t max_objects = 12);
// The unit of PartLine::filament.
wxString              part_lines_unit(const PrintStatistics& statistics);

} // namespace GUI
} // namespace Slic3r

#endif // slic3r_SlicedInfoText_hpp_
