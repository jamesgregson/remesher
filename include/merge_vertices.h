#ifndef TRIMESH_MERGE_VERTICES_H
#define TRIMESH_MERGE_VERTICES_H

#include <vector>

namespace trimesh {

// Merges vertices with exactly the same coordinates into one, so that
// surfaces exported as separate patches (e.g. a mesh written one face or
// one patch at a time, or an STL) become connected along their shared
// seams.
//
// After merging, triangles that lost a corner (two corners now the same
// vertex) are removed, as are repeats of a triangle already present with
// the same three vertices in either orientation. Vertices no longer used by
// any triangle, including the merged-away copies, are removed and the
// remaining ones renumbered in their original order.
//
// coords: flat xyz coordinates. tris: 0-based triangle indices, three per
// triangle. Both are rewritten in place. Returns the number of vertices
// merged into another.
//
// If no two vertices coincide, coords and tris are left unchanged.
//
// Throws std::invalid_argument if a triangle index is out of range.
//
// If old_to_new is given, it receives, for each original vertex, the index
// of the vertex it became (-1 if it is no longer used by any triangle).
int merge_coincident_vertices(std::vector<double>& coords, std::vector<int>& tris,
                              std::vector<int>* old_to_new = nullptr);

}  // namespace trimesh

#endif
