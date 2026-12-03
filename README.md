remesher
========

A simple feature-preserving isotropic remesher based on edge flips, edge collapses and vertex repositioning.

This is pre-alpha code! Use at your own risk. I cannot support it!

## Requirements

A C++17 compiler and CMake 3.16 or newer.

The required headers from https://github.com/jamesgregson/utilities (string handling, geometry functions and command line arguments) are vendored in `third_party/utilities/`, so no separate download is needed.

## Building

```
<path>/remesher$ cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
<path>/remesher$ cmake --build build
```

This builds the `remesher` command line tool into `bin/`, along with a static library (`remesher_lib`) you can link into your own code.

## Testing

```
<path>/remesher$ cd build && ctest --output-on-failure
```

## Meshing

Run with no options to see the command line arguments:

```
<path>/remesher$ ./bin/remesher
...
Parameters:
  -input  <String>  [REQUIRED] input file in .obj format
  -output <String>  [REQUIRED] output file in .obj format
Optional parameters:
  -size   <Real>    [OPTIONAL] edge length as fraction of bounding box longest side, default: 0.02
  -feat   <Real>    [OPTIONAL] feature threshold, degrees, default: 45
  -iters  <Integer> [OPTIONAL] number of remeshing iterations to perform, default: 10
  -minloop <Integer> [OPTIONAL] never coarsen a closed feature or boundary loop below this many vertices (0: no limit), default: 8
  -noflip           [OPTIONAL] don't flip edges between coplanar input triangles before remeshing, default: off
  -noangleflip      [OPTIONAL] don't flip non-feature edges to improve angles after each iteration, default: off
  -novalence        [OPTIONAL] don't collapse edges between two valence-5 vertices, default: off
  -nobalance        [OPTIONAL] don't flip edges to move valence from vertices above 6 to vertices below 6, default: off
  -novalence4       [OPTIONAL] don't remove valence-4 vertices, default: off
  -novalence3       [OPTIONAL] don't remove valence-3 vertices, default: off
  -untracked        [OPTIONAL] project onto the nearest input point anywhere instead of walking the input surface from each vertex's own triangle, default: off
```

For example:

```
<path>/remesher$ ./bin/remesher -input meshes/bunny.obj -output bunny_remesh.obj -size 0.01 -feat 180
```

Input must be a triangle mesh in OBJ format. Edges whose dihedral angle exceeds `-feat` degrees (and all boundary edges) are preserved as sharp features; use `-feat 180` to disable feature detection for smooth models. Vertices are kept on the input surface by walking it: each remembers the input triangle it lies on, and after it moves, the nearest input point is searched for among the triangles connected to that one within the distance it moved. Unlike a plain nearest-point search, this can't snap a vertex onto the far side of a thin wall or fin. The same angle also picks out the features of the feature lines themselves ("feature-features"): vertices where a line ends, where three or more lines meet, or where a line bends by more than `-feat`. These stay fixed, and the input's junctions are never removed. Closed feature lines with no junction on them, such as the rim of a hole or a closed boundary, are never coarsened below `-minloop` vertices (default 8), so small holes stay round. For a loop's corners to stay below the feature angle, it needs about 360/`-feat` vertices: 8 at 45°, 12 at 30°.

Six steps improve triangle shapes and connectivity. All are on by default:

- **Input flip** (turn off with `-noflip`). CAD exports often split flat faces into slivers. Before remeshing, wherever two input triangles are coplanar and form a convex quad, their shared edge is flipped to the other diagonal if that raises the smallest angle of the pair. This only changes how flat faces are split into triangles, never the shape, and gives the remesher better triangles to project onto.
- **Angle flips after each iteration** (turn off with `-noangleflip`). Non-feature edges are flipped where that raises the smallest angle of their two triangles. An edge qualifies only if it and the new diagonal both have a dihedral angle under 20% of `-feat`. A flip is skipped if it would fold the surface or make any edge around it a feature.
- **Valence-5 pair collapse** (turn off with `-novalence`). Each iteration, an edge joining two ordinary (non-feature) vertices that each have five neighbours is collapsed into one six-neighbour vertex at the edge's midpoint on the surface. The collapse is skipped if a triangle would invert or tilt past `-feat`, or if any triangle around the merged vertex would get an angle under 10°. On the sample meshes it raises the share of six-neighbour vertices by 3–7 points and cuts the number of 5–5 edges by 30–100%.
- **Valence balancing** (turn off with `-nobalance`). At the end of each iteration, wherever an ordinary vertex with fewer than six neighbours shares an edge with one that has more than six, the two other edges of their triangles that meet at the high-valence vertex are considered for flipping. Flipping either one moves a neighbour from the high-valence vertex to the low-valence one. A candidate must pass the same checks as the valence-5 collapse, and the total distance from six neighbours of the four vertices involved must go down. Of the candidates that qualify, the one whose new triangles have the largest smallest angle is flipped. On the CAD sample meshes this cuts edges between under- and over-connected vertices by about 10%. On smooth meshes like the bunny, which the valence-5 collapse already leaves very regular, it makes little difference.
- **Valence-3 removal** (turn off with `-novalence3`). At the end of each iteration, every ordinary (non-feature) vertex with three neighbours is removed and its three triangles replaced by one. It is skipped only where that would break the mesh: when a neighbour also has only three neighbours, or the vertex is on a boundary.
- **Valence-4 removal** (turn off with `-novalence4`). At the end of each iteration, every ordinary (non-feature) vertex with four neighbours is removed. The four-sided gap is filled with one of its two diagonals, which must pass the same checks as the valence-5 collapse. If both pass, the one with the larger smallest angle is used. On the sample meshes this removes nearly all valence-4 vertices away from sharp edges.

On the sample meshes, the input flip cuts the number of output triangles under 1° by 30–40%. The angle flips lower the share of triangles with an angle under 30° on most meshes, for example from 22% to 9% on `9x1_ratio_plate` and from 27% to 1% on `core_xy_axis_end`. Together these steps leave 15–20% fewer triangles at the same edge length, because well-shaped triangles cover the surface with fewer of them.

`run_suite.py` remeshes the sample models in `meshes/` into `output/`:

```
<path>/remesher$ python3 run_suite.py              # all sample meshes
<path>/remesher$ python3 run_suite.py bunny gear2  # selected meshes
```

## Interactive viewer

`remesher_viewer` loads a mesh, lets you adjust the remeshing parameters, and shows the result next to the input as you change them. It also shows feature edges and quality statistics (edge length spread and a histogram of triangle angles) for both meshes. Remeshing runs in the background, so the window stays responsive.

```
<path>/remesher$ ./bin/remesher_viewer                       # opens meshes/bunny.obj
<path>/remesher$ ./bin/remesher_viewer meshes/gear2.obj --up z
```

Controls: drag to rotate (arcball: drag near the edge of the view to roll), right-drag up or down or scroll to zoom, middle-drag or shift-drag to pan, Ctrl/Cmd+R to remesh.

The "Degenerate triangles" section highlights problem triangles in both meshes, each kind in its own colour, with counts for the input and the result. "Previous" and "Next" move the camera to them one at a time:

- **Coincident vertices**: two corners at the same position (a zero-length edge)
- **Zero-area caps**: three distinct corners on one straight line
- **Thin caps**: smallest angle below the threshold (default 1°) and one angle above 150°, so a corner lies almost on the opposite edge
- **Needles**: smallest angle below the threshold and no angle near 180°, so one edge is much shorter than the others

Markers on the far side of the surface are drawn dimmed.

The "Irregular vertices" section marks interior vertices with fewer than 6 edges (green) or more than 6 (violet), with counts for both meshes. In a regular triangle grid every vertex has 6. Both are off by default. Boundary vertices are not counted, and only markers on the visible side of the surface are drawn.

Use "Save remeshed mesh..." to write the result as OBJ.

The viewer is built with [slikui](https://github.com/jamesgregson/slikui) (vendored in `third_party/slikui/`) and needs GLFW and OpenGL 3.3 (macOS or Linux). If GLFW isn't found, CMake skips the viewer and builds everything else. Install it with `brew install glfw` (macOS) or `apt install libglfw3-dev` (Debian/Ubuntu).

## Using the library

```cpp
#include "remesher.h"

trimesh::remesher_options opts;
opts.target_edge_length = 0.5;   // in model units
opts.feature_angle      = 30.0;  // degrees
opts.iterations         = 10;
opts.min_loop_vertices  = 8;     // smallest closed feature loop

std::vector<double> out_coords;  // flat x,y,z
std::vector<int>    out_tris;    // 0-based vertex indices, 3 per triangle
trimesh::remesh(opts, coords, tris, out_coords, out_tris);
```

`opts.flip_planar_input`, `opts.flip_for_angles`, `opts.collapse_valence5_pairs`, `opts.balance_valence`, `opts.remove_valence3` and `opts.remove_valence4` control these steps. To apply the input flip on its own, call `trimesh::flip_planar_edges(coords, tris)` from `planar_flip.h`.

`obj_io.h` provides `trimesh::load_obj` and `trimesh::save_obj`. Errors are reported by throwing standard exceptions.

## Layout

| Path | Contents |
|---|---|
| `include/` | public headers: `remesher.h` (API), `mesh.h` (mesh data structure), `obj_io.h`, `planar_flip.h` |
| `src/` | library sources and the command line tool (`main.cpp`) |
| `viewer/` | the interactive viewer (`remesher_viewer`) |
| `tests/` | unit tests, run via CTest |
| `meshes/` | sample input models (sources of the non-CAD ones in `meshes/SOURCES.md`) |
| `third_party/` | vendored dependencies: `utilities` helper headers, `slikui` UI library |

## Example outputs

![bunny](https://github.com/jamesgregson/remesher/blob/master/images/bunny.png)

![cad model](https://github.com/jamesgregson/remesher/blob/master/images/cad1.png)

![cad model](https://github.com/jamesgregson/remesher/blob/master/images/cad2.png)

![cad model](https://github.com/jamesgregson/remesher/blob/master/images/cad3.png)
