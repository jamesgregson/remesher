#ifndef TRIMESH_CAP_REMOVAL_H
#define TRIMESH_CAP_REMOVAL_H

#include <vector>

namespace trimesh {

// Removes caps that touch the mesh's crease network. A cap is a triangle
// whose smallest angle is below 1 degree and whose largest angle is above
// 150 degrees: its apex lies almost on the opposite edge, and its normal is
// meaningless. The crease network is the edges whose dihedral angle exceeds
// feature_angle (degrees), plus boundary edges.
//
// Each such cap is removed by inserting its apex into the opposite edge:
// the triangle across that edge is split in two at the apex, the cap is
// deleted, and the apex moves to the position that minimises the quadric
// error (sum of squared distances, weighted by area) to the planes of the
// triangles around it and of the triangle that was split. Creases at the
// apex not involving a cap add constraint planes, so the apex stays on them.
//
// A removal is made only if the apex moves no more than tolerance (model
// units) from any of those planes and from those creases, no triangle around
// it turns over, no new cap is made (unless the cap removed has no area:
// any triangle with area is better), and the mesh stays manifold. Caps
// with an edge listed in fixed_edges (pairs of vertex indices), or with an
// edge that is non-manifold (more than two triangles, or a direction used
// twice), are left alone. Vertices are not added or removed, so vertex indices stay valid.
//
// features (pairs of vertex indices), if given, is the crease network
// instead of the dihedral test (boundary edges count either way). It is
// updated as edges are split: a feature edge (a,b) that the apex p of a cap
// is inserted into becomes (a,p) and (p,b), both edges the mesh already
// has. splits, if given, receives (a, b, p) for every insertion.
//
// Returns the number of caps removed. Throws std::invalid_argument if a
// triangle index is out of range.
int remove_feature_caps(std::vector<double>& coords, std::vector<int>& tris, double feature_angle,
                        double tolerance, const std::vector<int>* fixed_edges = nullptr,
                        std::vector<int>* features = nullptr, std::vector<int>* splits = nullptr);

}  // namespace trimesh

#endif
