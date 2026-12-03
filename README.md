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
```

For example:

```
<path>/remesher$ ./bin/remesher -input meshes/bunny.obj -output bunny_remesh.obj -size 0.01 -feat 180
```

Input must be a triangle mesh in OBJ format. Edges whose dihedral angle exceeds `-feat` degrees (and all boundary edges) are preserved as sharp features; use `-feat 180` to disable feature detection for smooth models.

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

Controls: drag to orbit, right-drag or shift-drag to pan, scroll to zoom, Ctrl/Cmd+R to remesh. Use "Save remeshed mesh..." to write the result as OBJ.

The viewer is built with [slikui](https://github.com/jamesgregson/slikui) (vendored in `third_party/slikui/`) and needs GLFW and OpenGL 3.3 (macOS or Linux). If GLFW isn't found, CMake skips the viewer and builds everything else. Install it with `brew install glfw` (macOS) or `apt install libglfw3-dev` (Debian/Ubuntu).

## Using the library

```cpp
#include "remesher.h"

trimesh::remesher_options opts;
opts.target_edge_length = 0.5;   // in model units
opts.feature_angle      = 30.0;  // degrees
opts.iterations         = 10;

std::vector<double> out_coords;  // flat x,y,z
std::vector<int>    out_tris;    // 0-based vertex indices, 3 per triangle
trimesh::remesh(opts, coords, tris, out_coords, out_tris);
```

`obj_io.h` provides `trimesh::load_obj` and `trimesh::save_obj`. Errors are reported by throwing standard exceptions.

## Layout

| Path | Contents |
|---|---|
| `include/` | public headers: `remesher.h` (API), `mesh.h` (mesh data structure), `obj_io.h` |
| `src/` | library sources and the command line tool (`main.cpp`) |
| `viewer/` | the interactive viewer (`remesher_viewer`) |
| `tests/` | unit tests, run via CTest |
| `meshes/` | sample input models |
| `third_party/` | vendored dependencies: `utilities` helper headers, `slikui` UI library |

## Example outputs

![bunny](https://github.com/jamesgregson/remesher/blob/master/images/bunny.png)

![cad model](https://github.com/jamesgregson/remesher/blob/master/images/cad1.png)

![cad model](https://github.com/jamesgregson/remesher/blob/master/images/cad2.png)

![cad model](https://github.com/jamesgregson/remesher/blob/master/images/cad3.png)
