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
  -curv   <Real>    [OPTIONAL] shorten edges where the surface curves so its normal turns at most this many degrees per edge (0: uniform), default: 0
  -maxrefine <Real> [OPTIONAL] curvature refinement never makes edges shorter than the target edge length divided by this, default: 10
  -stripwidth <Real> [OPTIONAL] creases closer together than this fraction of the target edge length are measured across each other: folds are dropped, near-duplicates merged (0: off), default: 0.3
  -minfeature <Real> [OPTIONAL] drop dangling crease lines, and loop-free crease clusters, shorter than this fraction of the target edge length; loops are never dropped (0: off), default: 1
  -minloop <Integer> [OPTIONAL] never coarsen a closed feature or boundary loop below this many vertices (0: no limit), default: 8
  -noalign          [OPTIONAL] don't flip diagonals to follow the input's curvature, default: off
  -alignangle <Real> [OPTIONAL] flips that align diagonals with the curvature may not create angles below this (degrees), default: 30
  -merge            [OPTIONAL] merge input vertices with exactly the same coordinates before remeshing, default: off
  -noflip           [OPTIONAL] don't flip edges between coplanar input triangles before remeshing, default: off
  -nocaps           [OPTIONAL] don't remove input caps (smallest angle < 1 deg, largest > 150) on the crease network before remeshing, default: off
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

Input must be a triangle mesh in OBJ format. Edges whose dihedral angle exceeds `-feat` degrees (and all boundary edges) are preserved as sharp features; use `-feat 180` to disable feature detection for smooth models. Vertices are kept on the input surface by walking it: each remembers the input triangle it lies on, and after it moves, the nearest input point is searched for among the triangles connected to that one within the distance it moved. Unlike a plain nearest-point search, this can't snap a vertex onto the far side of a thin wall or fin. The same angle also picks out the features of the feature lines themselves ("feature-features"): vertices where a line ends, where three or more lines meet, or where a line bends by more than `-feat`. These stay fixed, and the input's junctions are never removed. Other feature vertices slide along their line during smoothing, to whichever of two targets gives their triangles the larger smallest angle: the midpoint of their two neighbours on the line, which evens out spacing, or the centre of their triangles, which keeps the two sides of a narrow strip between parallel features staggered instead of out of step. Closed feature lines with no junction on them, such as the rim of a hole or a closed boundary, are never coarsened below `-minloop` vertices (default 8), so small holes stay round. For a loop's corners to stay below the feature angle, it needs about 360/`-feat` vertices: 8 at 45°, 12 at 30°.

Creases the output can't resolve are filtered out of the input's features before remeshing. Input meshes often contain needles, slivers and caps. A thin triangle's normal is set by its tiny height, so it can tilt far from the surface around it, and per-edge dihedral angles then mark its edges as creases. Those are often two parallel lines a fraction of an edge apart, which no edge length can mesh. So each candidate crease is judged at the scale of the output: from points near both ends and the middle of the edge, a straight line is walked across the surface on each side, perpendicular to the edge and unfolded over every edge it crosses, for `-stripwidth` (default 0.3) times the local target edge length.
- If the surface at the two ends of the walk turns by less than `-feat`, the crease is a fold of bad triangles and is dropped.
- If a walk crosses an edge that bends more sharply, the crease is dropped in favour of that edge, so a crease split over a sliver becomes one line. Equal bends, as on a narrow face between two right angles, are settled by the walk's direction, so one side of a strip wins all along it.
- A crease is dropped only if every walk agrees. Two lines that meet at a shallow angle are close only near where they meet, so they keep their full length.
- A walk that reaches a boundary drops the crease, since the boundary is the line that is kept.
- A closed loop of creases with no junction on it, such as the rim of a hole, is always kept whole. Only a hand edit removes it.

No triangle with a smallest angle under 20° gets feature edges on all three sides unless you add all three by hand. In input feature selection, if all three of such a triangle's edges would be features, one crease is dropped: the one opposite the corner with the fewest other feature edges, so the line through that corner stays connected. Boundaries and hand-added edges are never dropped. During remeshing, a collapse that would give such a triangle three feature edges is refused.

Then `-minfeature` (default 1, also times the local target edge length) removes leftovers: crease lines with a free end that are shorter than that, and groups of connected creases that contain no loop, touch no boundary, and fit in a box with a shorter diagonal. Loops and boundaries are never removed.

Across the sample meshes with sharp features, the two filters cut output triangles under 10° from 2159 to 304, and under 20° from 3550 to 1024. A wider `-stripwidth` (0.5) removes slightly more, but it also merges real creases about half an edge apart, such as both edges of a thin flange. They mesh acceptably as two lines and poorly as one. The viewer's input feature display uses the same filters, so the effect of these settings shows before remeshing.

`-curv` (off by default) makes the edge length adapt to curvature: where the input curves sharply, edges are shortened so the surface normal turns by at most about that many degrees along one edge, down to `-size` divided by `-maxrefine` (default 10). Edge lengths grow back gradually away from curved regions. Smoothing weights each triangle by its area relative to the target area there, so it evens out triangle sizes relative to the sizing field instead of pulling them back to one size (which made splits and collapses undo it every iteration). Each iteration ends with smoothing, after all connectivity changes, so every new or reconnected vertex is relaxed. Each input triangle's limit is the distance (between triangle centres, not crossing a feature crease) at which the input's normal has turned by more than the angle. Triangles too thin to have a reliable normal (an angle under 1°) are ignored. Where the input's triangles are larger than the target edge length, each facet is flat and nothing is refined: shorter edges can't follow curvature the input doesn't have. A shallow crease below `-feat` counts as curvature and gets shorter edges beside it; lower `-feat` to keep it as a feature instead.

Diagonals follow the curvature (turn off with `-noalign`). Of the two diagonals of a quad of triangles, the one running along the direction in which the surface curves less bends it less; the one across the curvature dents it, which shows as a chipped look on fillets and cylinders. The direction comes from the input's curvature tensor (Cohen-Steiner and Morvan), averaged over each quad's neighbourhood so a coarse input's facets and single bad triangles don't dominate; degenerate triangles and feature creases are left out of it. No valence or balancing flip may swap a diagonal for a clearly worse aligned one (angle flips may, so they can still repair thin triangles), and after each iteration edges are flipped to the better aligned diagonal unless a triangle would get an angle under `-alignangle` (default 30°) that neither old triangle had. Where the surface curves about equally in every direction (spheres, noisy scans, flat faces) neither diagonal is preferred. On a cylinder at a coarse edge length it cuts edges bent more than 15° from 148 to 7. Across the sample meshes it costs some regularity (valence-6 vertices 75% → 72%), about 6% more triangles under 20°, and roughly twice the run time; where curvature has no clear direction it gains little. A lower `-alignangle` aligns more diagonals with thinner triangles.

Meshes exported one face or patch at a time (and STL files) often repeat a vertex wherever patches meet, so the seams are open boundaries to the remesher: they are kept as features and each patch is remeshed separately. `-merge` merges input vertices with exactly the same coordinates first, then drops triangles that lose a corner and repeats of a triangle. It is off by default. On `teapot`, whose patches are disconnected this way, it cuts the output's boundary edges from 1036 to 160 (the real openings) and raises the share of six-neighbour vertices from 49% to 75%.

Six steps improve triangle shapes and connectivity. All are on by default:

- **Input cap removal** (turn off with `-nocaps`). After the input flip, input triangles with a smallest angle under 1° and a largest over 150° (caps) that have an edge on the crease network (dihedral above `-feat`, or a boundary) are removed. A cap's normal is meaningless and makes false creases. The cap's apex is inserted into the opposite edge: the triangle across that edge is split in two at the apex, and the cap is deleted. The apex moves to the minimum of its quadric error: squared distances to the planes of the triangles around it and the split triangle, weighted by area, plus constraint planes that keep it on creases not made by caps. A removal is made only if:
  - the apex moves at most 1% of the target edge length from those planes and creases;
  - no triangle turns over;
  - no new cap is made;
  - the mesh stays manifold.

  `remove_feature_caps()` in `cap_removal.h` does this on its own. On `harddrive` it removes 24 of the 90 caps that touch creases. Most of the others are rejected because the split would make a new cap, or because every triangle around the apex is also under 1°.
- **Input flip** (turn off with `-noflip`). CAD exports often split flat faces into slivers. Before remeshing, wherever two input triangles are coplanar and form a convex quad, their shared edge is flipped to the other diagonal if that raises the smallest angle of the pair. This only changes how flat faces are split into triangles, never the shape, and gives the remesher better triangles to project onto.
- **Angle flips after each iteration** (turn off with `-noangleflip`). Non-feature edges are flipped where that raises the smallest angle of their two triangles. A flip must also meet three conditions:
  - the dihedral angle across the new diagonal is no larger than across the old edge;
  - the surface moves (the distance between the two diagonals) by at most 15% of the target edge length;
  - it doesn't fold the surface or make any edge around it a feature.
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

`remesher_viewer` loads a mesh, lets you adjust the remeshing parameters, and shows the result next to the input as you change them. It also shows feature edges and quality statistics (edge length spread and a histogram of triangle angles) for both meshes. The feature edges are drawn as thick orange lines with a dark outline. They are the remesher's own: on the input, the ones it finds before remeshing with the current feature angle and preprocessing (`trimesh::find_feature_edges`); on the result, the ones it preserved (returned by `remesh()`), not a recomputation from the result's angles. Remeshing runs in the background, so the window stays responsive.

```
<path>/remesher$ ./bin/remesher_viewer                       # opens meshes/bunny.obj
<path>/remesher$ ./bin/remesher_viewer meshes/gear2.obj --up z
<path>/remesher$ ./bin/remesher_viewer meshes/fandisk.obj --smooth   # start with smooth shading
```

Controls: drag to rotate (arcball: drag near the edge of the view to roll), right-drag up or down or scroll to zoom, middle-drag or shift-drag to pan, double-click to fit the mesh to the view without changing its orientation, Ctrl/Cmd+R to remesh. Rotation always turns about the mesh centre (or about the triangle "Previous"/"Next" last moved to), and fitting keeps that centre in the middle of the view, so the mesh doesn't drift as you rotate.

What is drawn over each view is set separately: the layers button in the top right corner of the input and the remeshed view opens a pop-over with that view's toggles for feature edges, each kind of degenerate triangle, and irregular vertices, with that mesh's counts.

The "Degenerate triangles" section highlights problem triangles in both meshes, each kind in its own colour, with counts for the input and the result. "Previous" and "Next" move the camera to them one at a time, through the kinds shown on the mesh being stepped through:

- **Coincident vertices**: two corners at the same position (a zero-length edge)
- **Zero-area caps**: three distinct corners on one straight line
- **Thin caps**: smallest angle below the threshold (default 20°) and one angle above 150°, so a corner lies almost on the opposite edge
- **Needles**: smallest angle below the threshold and no angle near 180°, so one edge is much shorter than the others

Markers on the far side of the surface are drawn dimmed.

The "Irregular vertices" section marks interior vertices with fewer than 6 edges (green) or more than 6 (violet), with counts for both meshes. In a regular triangle grid every vertex has 6. Both are off by default (turn them on from a view's layers button). Boundary vertices are not counted, and only markers on the visible side of the surface are drawn.

Clicking in the input view edits features. Dragging still turns the view. A click toggles the nearest edge (within 10 points): a feature edge stops being one, and any other edge becomes one. A shift-click removes all feature edges of the triangle under the cursor. Boundary edges are always features. Ctrl/Cmd+Z undoes an edit. A double-click still fits the view and undoes its first click's edit. Edits are passed to the remesher as `added_features` and `removed_features`, and the feature angle and filters don't override them. Opening another mesh clears them.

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
opts.feature_strip_width = 0.3;  // creases closer than this (x target) are judged across each other
opts.min_feature_length = 1.0;   // drop shorter crease spurs, loops and clusters (x target)
opts.added_features   = {};      // edges (input vertex index pairs) forced to be features
opts.removed_features = {};      // edges never treated as creases

std::vector<double> out_coords;  // flat x,y,z
std::vector<int>    out_tris;    // 0-based vertex indices, 3 per triangle
trimesh::remesh(opts, coords, tris, out_coords, out_tris);
```

`opts.merge_vertices`, `opts.flip_planar_input`, `opts.flip_for_angles`, `opts.collapse_valence5_pairs`, `opts.balance_valence`, `opts.remove_valence3` and `opts.remove_valence4` control these steps. To apply the input flip on its own, call `trimesh::flip_planar_edges(coords, tris)` from `planar_flip.h`; to merge vertices on their own, call `trimesh::merge_coincident_vertices(coords, tris)` from `merge_vertices.h`.

`obj_io.h` provides `trimesh::load_obj` and `trimesh::save_obj`. Errors are reported by throwing standard exceptions.

## Layout

| Path | Contents |
|---|---|
| `include/` | public headers: `remesher.h` (API), `mesh.h` (mesh data structure), `obj_io.h`, `planar_flip.h`, `merge_vertices.h` |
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
