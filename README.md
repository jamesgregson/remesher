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
| `tests/` | unit tests, run via CTest |
| `meshes/` | sample input models |
| `third_party/utilities/` | vendored helper headers |

## Example outputs

![bunny](https://github.com/jamesgregson/remesher/blob/master/images/bunny.png)

![cad model](https://github.com/jamesgregson/remesher/blob/master/images/cad1.png)

![cad model](https://github.com/jamesgregson/remesher/blob/master/images/cad2.png)

![cad model](https://github.com/jamesgregson/remesher/blob/master/images/cad3.png)
