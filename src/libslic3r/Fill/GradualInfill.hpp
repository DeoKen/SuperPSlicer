// Gradual infill under tops: below every area where solid infill lies on the sparse infill, the sparse infill gets denser in
// steps. Every step is made of parallel lines, turned by 90 degrees and with a smaller distance than the step below it,
// thus every step only bridges the gaps of the step below.
#ifndef slic3r_GradualInfill_hpp_
#define slic3r_GradualInfill_hpp_

#include <vector>

#include "libslic3r/ExPolygon.hpp"
#include "libslic3r/Polygon.hpp"
#include "libslic3r/Polyline.hpp"

namespace Slic3r {

class PrintRegionConfig;

// An area where solid infill lies on the sparse infill of the layer below.
struct GradualInfillTop
{
    // Bottom of the solid infill, unscaled.
    double   bottom_z;
    Polygons polygons;
};

// Part of the sparse infill of a layer that belongs to a step, 0 = right below the top.
struct GradualInfillArea
{
    int        step;
    ExPolygons expolygons;
};

// Densities in percent of the steps from the top down. Empty when switched off, without sparse infill, or when the sparse infill
// has about the same gaps as the top step.
std::vector<double> gradual_infill_densities(const PrintRegionConfig &config);

// Steps of the sparse infill areas of a layer.
// tops: the tops above the layer with the distance from the top of the layer (print_z) to the top's bottom in bottom_z.
std::vector<GradualInfillArea> gradual_infill_areas(
    const PrintRegionConfig &config, const ExPolygons &internal, const std::vector<GradualInfillTop> &tops, double spacing);

// Tops a little below another top next to them (engraved text, gentle slopes) use the steps of the upper top: their bottom_z is
// raised by up to max_shift, so that the lines of the steps don't change their direction around them.
void align_gradual_infill_tops(std::vector<GradualInfillTop> &tops, double max_shift, double max_distance);

// The parts of the lines inside or outside of an area. Cut segment by segment and joined again: Clipper sometimes returns the points
// of an open line with horizontal segments in the wrong order, which gave slanted lines through the infill.
Polylines gradual_infill_cut(const Polylines &lines, const ExPolygons &area, bool inside);

} // namespace Slic3r

#endif // slic3r_GradualInfill_hpp_
