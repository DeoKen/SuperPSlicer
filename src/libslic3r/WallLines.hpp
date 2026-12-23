#ifndef slic3r_WallLines_hpp_
#define slic3r_WallLines_hpp_

#include <optional>
#include <vector>

#include <admesh/stl.h>

#include "Point.hpp"
#include "TriangleSelector.hpp"

namespace Slic3r {

// Fork: lines going up the walls of a mesh, for the Line tool of the seam painting.
// A corner is where the outline of the layers turns: the angle between the horizontal directions of two facets.
// All coordinates are world coordinates (Z up, mm), angles are in degrees.
class WallLines
{
public:
    // A point of a line and the facet the line runs on from this point to the next one.
    struct LinePoint
    {
        Vec3d point;
        int   facet;
    };
    // From the bottom to the top.
    using Line = std::vector<LinePoint>;

    // The facets of a wall, up to the corners.
    struct Wall
    {
        std::vector<int> facets;
        // No corners on both sides (a round part, a part with one corner only): the wall goes all around.
        bool             closed{ false };
    };

    // A band of a wall: the points of `facets` within `half_width` of the vertical plane through `center` (across the
    // plane, `across` is its horizontal unit normal) and between the two heights.
    struct Strip
    {
        std::vector<int> facets;
        Vec3d            center;
        Vec3d            across;
        double           half_width;
        double           z_min;
        double           z_max;
    };

    // A corner that is rounded or chamfered, or the whole end of a thin wall: what lies between two straight sides of the
    // outline, followed up and down from layer to layer.
    struct Rounding
    {
        // Along its middle (where half of the turn is done), and through the point it was asked for, at the same distance
        // from the middle all the way.
        Line             middle;
        Line             through;
        // Of the middle from the point.
        double           distance;
        // Along the outline at the height of the point.
        double           width;
        std::vector<int> facets;
        // The facet it was asked for is one of its facets.
        bool             hit;
    };

    // trafo: from the mesh to the world coordinates.
    WallLines(const indexed_triangle_set &its, const Transform3d &trafo);

    // The corner nearest to a point of a facet, reached over the surface within max_distance, followed to its ends.
    // Empty if there is none.
    Line corner_line(int facet, const Vec3d &point, double max_distance, double corner_angle) const;
    // The rounding a point of a facet is on, or else the nearest one within max_distance.
    std::optional<Rounding> rounding(int facet, const Vec3d &point, double max_distance, double corner_angle) const;
    // The line straight up and down the wall through a point of a facet, to where the wall ends (a ledge, the top).
    // Empty on a flat facet.
    Line straight_line(int facet, const Vec3d &point) const;
    // The wall around a facet. No facets if the facet is flat.
    Wall wall(int facet, double corner_angle) const;
    // The flat side around a facet, up to where the outline starts turning, for a closed wall (a box with rounded corners).
    // No facets if it is narrower than min_width at the height of the point.
    std::vector<int> flat_side(int facet, const Vec3d &point, double min_width) const;
    // The band of the wall around a point of a facet. No facets if the facet is flat.
    Strip strip(int facet, const Vec3d &point, double width, double z_min, double z_max) const;

    // For drawing, world coordinates.
    indexed_triangle_set facets_mesh(const std::vector<int> &facets) const;
    // Cut to the strip.
    indexed_triangle_set strip_mesh(const Strip &strip) const;

    // Paint on the selector of the same mesh.
    void paint_line(TriangleSelector &selector, const Line &line, double radius, TriangleStateType state) const;
    void paint_strip(TriangleSelector &selector, const Strip &strip, TriangleStateType state) const;

private:
    struct Edge
    {
        int   v0, v1;
        int   facet;
        float turn;
    };

    // A rounding cut by one layer: the points along the outline and the facet from each one to the next.
    struct RoundingCut
    {
        std::vector<Vec2f> points;
        std::vector<int>   facets;
        // Length along the outline to the middle, and all of it.
        float              middle;
        float              width;
        // The direction the middle faces and the turn from side to side (degrees, negative = a hollow corner).
        Vec2f              direction;
        float              turn;
        Vec3d              at(double length, double z, int &facet) const;
    };
    void   find_roundings();
    void   find_roundings(const std::vector<Vec2f> &points, const std::vector<int> &facets, std::vector<RoundingCut> &out) const;
    // Go on with the line of a rounding beyond its last layer, to where the edge ends: a leaning edge that is nearly flat
    // there is some mm long within a layer. Returns the length added.
    double extend(Line &line, const Vec2f &direction, bool up) const;
    double layer_z(size_t layer) const { return m_z_min + (double(layer) + 0.5) * m_layer_step; }

    Vec3d  vertex(int facet, int i) const { return m_vertices[m_facets[facet][i]]; }
    bool   is_flat(int facet) const { return m_directions[facet] == Vec2f::Zero(); }
    double turn(int facet1, int facet2) const;
    // The side of facet shared with neighbor.
    int    shared_side(int facet, int neighbor) const;

    Transform3d                m_trafo;
    std::vector<Vec3d>         m_vertices;
    std::vector<Vec3i>         m_facets;
    std::vector<Vec3i>         m_neighbors;
    // Horizontal unit direction a facet faces, zero for flat facets.
    std::vector<Vec2f>         m_directions;
    // The edges where the outline turns, the ones of each facet side (or -1) and of each vertex.
    std::vector<Edge>          m_edges;
    std::vector<Vec3i>         m_facet_edges;
    std::vector<int>           m_vertex_edges_start;
    std::vector<int>           m_vertex_edges;
    // The roundings of every layer of a fine slicing.
    double                                m_z_min{ 0. };
    double                                m_layer_step{ 0.2 };
    std::vector<std::vector<RoundingCut>> m_roundings;
};

// The part of the line of this height, centered on z and moved along to stay within the line. height 0 = all of it.
WallLines::Line clip_line_height(const WallLines::Line &line, double z, double height);

} // namespace Slic3r

#endif // slic3r_WallLines_hpp_
