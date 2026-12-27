///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
///|/
#ifndef slic3r_FillTiled_hpp_
#define slic3r_FillTiled_hpp_

#include <vector>

#include "FillRectilinear.hpp"
#include "libslic3r/Polygon.hpp"
#include "libslic3r/PrintConfig.hpp"

namespace Slic3r {

// Fork: solid infill split into tiles, each tile filled with monotonic lines of its own direction or with arcs. The surface stays flat and
// completely filled, the tiles show because the lines reflect the light differently.
// The pattern is centered at the object and the same on every layer.
class FillTiled : public FillRectilinear
{
public:
    explicit FillTiled(InfillPattern pattern) : m_pattern(pattern) {}
    Fill* clone() const override { return new FillTiled(*this); }
    ~FillTiled() override = default;

    Polylines fill_surface(const Surface *surface, const FillParams &params) override;
    // Already ordered: tile after tile, each tile always filled in the same direction.
    bool no_sort() const override { return true; }
    // Every tile adjusts its line spacing to its own width.
    const std::vector<coordf_t>* polyline_spacings() const override { return &m_polyline_spacings; }

    struct Tile {
        Polygon polygon;
        // Direction of the lines relative to the infill angle, radians.
        float   angle;
        // Filled with arcs around center instead of straight lines.
        bool    arcs { false };
        Point   center { 0, 0 };
    };
    // The tiles touching bbox (scaled), turned by rotation around center. line_spacing (mm) limits how small the tiles can get.
    static std::vector<Tile> make_tiles(InfillPattern pattern, double tile_size, double line_spacing, const BoundingBox &bbox, const Point &center, double rotation);

    // Tile size in mm, see solid_infill_tile_size.
    double tile_size { 12. };
    // How far the lines reach into the outline in mm, in addition to closing the gaps at their ends, see infill_overlap.
    // Without an outline the lines of two neighbor tiles overlap by it, each of them half.
    double outline_margin { 0. };
    // How far the surface is grown over the perimeters in mm, in addition to the overlap it already has.
    double perimeter_margin { 0. };
    // Print more plastic where the lines turn around and where the outlines meet. For the first layer: small holes are left there, the
    // next layer covers what is too much. Where too much would pile up, the lines are printed thinner.
    bool   thick_corners { false };
    // Print a line along the borders between the tiles, see solid_infill_tile_outline.
    bool   outline { false };

protected:
    // The tiles shall line up between the layers.
    float _layer_angle(size_t /* idx */) const override { return 0.f; }

private:
    InfillPattern         m_pattern;
    std::vector<coordf_t> m_polyline_spacings;
};

} // namespace Slic3r

#endif // slic3r_FillTiled_hpp_
