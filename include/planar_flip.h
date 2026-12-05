#ifndef TRIMESH_PLANAR_FLIP_H
#define TRIMESH_PLANAR_FLIP_H

#include <vector>

namespace trimesh {

// Improves the triangulation of the flat regions of a mesh without changing
// its shape. Each interior edge whose two triangles are coplanar (the far
// corner of one within 1e-6 of the quad's size of the other's plane, and,
// unless one has zero area, meeting within 1 degree) and form a
// convex quad is flipped to the quad's other diagonal if that raises the
// smallest angle of the pair. This repeats until no such flip remains, which
// makes each flat region a Delaunay triangulation of its vertices. It cleans
// up the slivers that CAD exports produce on planar faces.
//
// coords: flat xyz coordinates. tris: 0-based triangle indices, three per
// triangle, rewritten in place. Triangles keep their position in the array
// and their orientation. Returns the number of flips made.
//
// Throws std::invalid_argument if a triangle index is out of range.
//
// Edges listed in fixed_edges (pairs of vertex indices) are never flipped.
//
// Edges listed in features (pairs) are flipped only to remove a triangle
// with zero area whose third corner c lies on the edge (a,b): the feature
// then carries over to (a,c) and (c,b), which the mesh already has, and the
// list is updated. splits, if given, receives (a, b, c) for each such flip.
int flip_planar_edges(const std::vector<double>& coords, std::vector<int>& tris,
                      const std::vector<int>* fixed_edges = nullptr, std::vector<int>* features = nullptr,
                      std::vector<int>* splits = nullptr);

// Removes triangles with zero area (to rounding) whose third corner c lies
// inside their edge (a,b), by flipping (a,b) against the triangle across it
// when that one has area: its two halves, (c,a,d) and (d,b,c), replace the
// pair, so the surface does not change and the edges (a,c) and (c,b) that
// cover (a,b) remain. Triangles with zero area stacked along one line go one
// after another. Nothing else is flipped. Triangles keep their position in
// the array and their orientation. Returns the number of flips made.
//
// Throws std::invalid_argument if a triangle index is out of range.
int flip_zero_area_triangles(const std::vector<double>& coords, std::vector<int>& tris);

}  // namespace trimesh

#endif
