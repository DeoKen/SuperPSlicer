// Arches: sparse infill that exists only below what it has to carry. Straight parallel lines at fixed distances below every top;
// going down, every line opens in the middle between its two walls and both halves draw back to their wall at 45 degrees. Seen from the
// side each line is an arch, far below a top there is no infill.
#ifndef slic3r_FillArches_hpp_
#define slic3r_FillArches_hpp_

#include <vector>

#include "FillBase.hpp"
#include "libslic3r/Polygon.hpp"
#include "libslic3r/Polyline.hpp"

namespace Slic3r {

class PrintObject;
class PrintRegionConfig;

// Angle of the sparse or solid infill in radians, implemented in Fill.cpp.
double region_fill_angle(const PrintRegionConfig &config, const PrintObject &object, bool solid);

// A layer of the infill, scaled. All the polygons of a member are disjoint (union).
struct ArchesLayer
{
    // The area of the infill, ends at walls and solid infill.
    Polygons area;
    // The part of it where the lines are printed, without the steps of the gradual infill, which carry too.
    Polygons free;
    // The part of it that carries something other than the infill of the layer above.
    Polygons load;
    double   height { 0. };
};

// Lines of the layers, from the lowest up. angle: direction of the lines in radians, distance: between the lines, scaled.
// min_length: shorter lines are not printed, scaled.
std::vector<Polylines> arches_infill(const std::vector<ArchesLayer> &layers, double angle, double distance, double min_length);

class FillArches : public Fill
{
public:
    Fill* clone() const override { return new FillArches(*this); }
    ~FillArches() override = default;
    bool  is_self_crossing() override { return false; }

    // Lines of the layer (Layer::arches_infill()).
    Polylines lines;

protected:
    void _fill_surface_single(const FillParams              &params,
                              unsigned int                   thickness_layers,
                              const std::pair<float, Point> &direction,
                              ExPolygon                      expolygon,
                              Polylines                     &polylines_out) override;
    bool no_sort() const override { return false; }
};

} // namespace Slic3r

#endif // slic3r_FillArches_hpp_
