# Library API

The library depends only on the C++17 standard library. Link against `remesher_lib` (alias `remesher::remesher`; add `remesher/` with `add_subdirectory`). Headers live in `remesher/include/remesher/` and are included as `"remesher/<name>.h"`. Everything is in namespace `trimesh`. Meshes are passed as flat arrays:
- `coords`: x, y, z for each vertex;
- `tris`: three 0-based vertex indices per triangle;
- edge lists: pairs of vertex indices.

Errors are reported by throwing `std::invalid_argument` for bad options or indices, and `std::logic_error` if the mesh becomes inconsistent during remeshing.

## Remeshing

```cpp
#include "remesher/remesher.h"
#include "remesher/obj_io.h"

std::vector<double> coords, out_coords;
std::vector<int> tris, out_tris, out_features;
trimesh::load_obj("in.obj", coords, tris);

trimesh::remesher_options opts;
opts.target_edge_length = 0.5;
opts.feature_angle = 30.0;
trimesh::remesh(opts, coords, tris, out_coords, out_tris, out_features);

trimesh::save_obj("out.obj", out_coords, out_tris);
```

| Function | Purpose |
|---|---|
| `remesh(opts, coords, tris, out_coords, out_tris)` | Remesh. The output vectors are overwritten. |
| `remesh(..., out_features)` | Same, and also returns the feature edges it preserved, as indices into `out_coords`. |
| `find_feature_edges(opts, coords, tris, out_features)` | The features that would be used on the input, with edits applied. |
| `select_features(opts, coords, tris, selection)` | Step 1 of two-step remeshing: select features into a `feature_selection`. |
| `remesh(opts, coords, tris, selection, out_coords, out_tris, out_features)` | Step 2: remesh with exactly the given features. The options' feature settings and edits are ignored. |
| `prepare_input(opts, coords, tris, out_tris)` | The input triangles after merging and zero-area flips, as features are selected on them. |

Two-step remeshing lets you edit `selection.features` (and `selection.added`), or remesh several times without selecting the features again. The viewer works this way.

## `remesher_options`

**Sizing**

| Field | Default | Meaning |
|---|---|---|
| `target_edge_length` | 1.0 | In model units. Edges over 4/3 of this are split, under 4/5 collapsed. |
| `iterations` | 10 | Remeshing passes. |
| `curvature_angle` | 0 | Curvature-adaptive sizing in degrees per edge (0: uniform). |
| `max_refinement` | 10 | Smallest target is `target_edge_length / max_refinement`. |
| `presplit` | false | Split long input edges before the first iteration. **Problematic; leave off.** |

**Features**

| Field | Default | Meaning |
|---|---|---|
| `feature_angle` | 45 | Dihedral angle in degrees above which an edge is a crease. |
| `detect_features` | true | Off: only boundaries and `added_features` are features. |
| `feature_strip_width` | 0.3 | Judge creases across thin triangles at this fraction of the edge length (0: off). |
| `min_feature_length` | 1.0 | Drop crease spurs and loop-free clusters shorter than this (× edge length; 0: off). |
| `added_features`, `removed_features` | empty | Edge pairs that are forced on or off. Boundaries can't be removed. |
| `refine_features`, `coarsen_features` | true | Allow splitting and collapsing along feature lines. |
| `remesh_boundaries` | true | Split and collapse boundary edges too. |
| `min_loop_vertices` | 8 | Minimum vertices kept on a closed loop with no junction (0: no limit). |

**Input preparation**

| Field | Default | Meaning |
|---|---|---|
| `merge_vertices` | true | Merge vertices with identical coordinates. |
| `flip_zero_area` | true | Flip away zero-area triangles whose corner lies on an edge. |
| `flip_planar_input` | true | Flip edges between coplanar triangles to raise the smallest angle. |
| `remove_feature_caps` | true | Remove caps on the crease network. |

**Quality steps**

| Field | Default | Meaning |
|---|---|---|
| `align_diagonals`, `align_min_angle` | true, 30 | Flip diagonals to follow curvature without creating angles below `align_min_angle`. |
| `flip_for_angles` | true | Flip edges to raise the smallest angle after each iteration. |
| `collapse_valence5_pairs` | true | Collapse edges between two valence-5 vertices. |
| `balance_valence` | true | Flip edges to move valence from vertices above 6 to vertices below 6. |
| `remove_valence3`, `remove_valence4` | true | Remove interior vertices of valence 3 and 4. |
| `improve_feature_fans` | true | Fix thin triangles next to feature vertices. |
| `protect_feature_ends` | true | Refuse folding splits near the ends of feature lines. |

**Execution**

| Field | Default | Meaning |
|---|---|---|
| `tracked_projection` | true | Project by walking the input surface from each vertex's triangle. |
| `multithreading` | false | Use a shared 5-thread pool. The result is identical. |
| `progress` | none | `void(int iteration, int total)`, called before each iteration. Throw from it to abort; the outputs are left untouched. |

## Helpers

| Header | Function |
|---|---|
| `obj_io.h` | `load_obj(filename, coords, tris)`, `save_obj(filename, coords, tris)` |
| `merge_vertices.h` | `merge_coincident_vertices(coords, tris, old_to_new*)`: returns the number of vertices merged. |
| `planar_flip.h` | `flip_planar_edges(coords, tris, fixed_edges*, features*, splits*)` and `flip_zero_area_triangles(coords, tris)`: each returns its flip count. |
| `cap_removal.h` | `remove_feature_caps(coords, tris, feature_angle, tolerance, fixed_edges*, features*, splits*)`: returns the number of caps removed. |
| `mesh.h` | The vertex/triangle mesh data structure the remesher uses internally. |
| `vec3.h`, `triangle.h`, `octree.h`, `closest_point_on_mesh.h` | Geometry helpers (from [utilities](https://github.com/jamesgregson/utilities)). |
