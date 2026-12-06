# Mesh sources

Most models in this folder are CAD parts. The following were added as extra test cases from public research collections; see the linked repositories for each model's original source and terms of use.

| File | Source | Why it is here |
|---|---|---|
| `fandisk.obj` | [common-3d-test-models](https://github.com/alecjacobson/common-3d-test-models) | standard benchmark for sharp-feature preservation |
| `rocker_arm.obj` | [common-3d-test-models](https://github.com/alecjacobson/common-3d-test-models) (`rocker-arm.obj`) | smooth CAD part with creases, genus 1 |
| `beetle.obj` | [common-3d-test-models](https://github.com/alecjacobson/common-3d-test-models) | two components, open boundaries, non-manifold edges |
| `teapot.obj` | [common-3d-test-models](https://github.com/alecjacobson/common-3d-test-models) | four separate open patches |
| `max_planck.obj` | [common-3d-test-models](https://github.com/alecjacobson/common-3d-test-models) (`max-planck.obj`) | large scanned surface with an open boundary |
| `screwdriver.obj` | [libigl-tutorial-data](https://github.com/libigl/libigl-tutorial-data) (`screwdriver.off`) | closed part with sharp and smooth regions |
| `camelhead.obj` | [libigl-tutorial-data](https://github.com/libigl/libigl-tutorial-data) (`camelhead.off`) | organic surface with an open boundary |
| `fertility.obj` | [libigl-tutorial-data](https://github.com/libigl/libigl-tutorial-data) (`fertility.off`) | organic, genus 4 |
| `knight.obj` | [libigl-tutorial-data](https://github.com/libigl/libigl-tutorial-data) (`decimated-knight.off`) | small closed organic mesh |
| `arm.obj` | [libigl-tutorial-data](https://github.com/libigl/libigl-tutorial-data) | closed organic mesh |
| `spot.obj` | [common-3d-test-models](https://github.com/alecjacobson/common-3d-test-models) | closed organic mesh |
| `cheburashka.obj` | [common-3d-test-models](https://github.com/alecjacobson/common-3d-test-models) | closed organic mesh |
| `homer.obj` | [common-3d-test-models](https://github.com/alecjacobson/common-3d-test-models) | closed organic mesh |
| `armadillo.obj` | [CGAL Data/data/meshes](https://github.com/CGAL/cgal/tree/master/Data/data/meshes) (`armadillo.off`) | closed organic mesh |
| `elephant.obj` | CGAL (`elephant.off`) | closed organic, genus 3 |
| `dino.obj` | CGAL (`dino.off`) | closed organic mesh |
| `femur.obj` | CGAL (`femur.off`) | closed organic, genus 2 |
| `hand.obj` | CGAL (`hand.off`) | closed organic mesh |
| `joint.obj` | CGAL (`joint.off`) | CAD, genus 2, many slivers |
| `part.obj` | CGAL (`part.off`) | small CAD part |
| `pinion.obj` | CGAL (`pinion.off`) | CAD gear, genus 1 |
| `rotor.obj` | CGAL (`rotor.off`) | CAD, genus 1 |
| `spool.obj` | CGAL (`spool.off`) | CAD part |
| `dragknob.obj` | CGAL (`dragknob.off`) | small CAD part |
| `couplingdown.obj` | CGAL (`couplingdown.off`) | CAD, genus 9 |
| `anchor.obj` | CGAL (`anchor.off`) | CAD, genus 4, almost all triangles thin |
| `turbine.obj` | CGAL (`turbine.off`) | CAD, genus 11 |
| `cheese.obj` | CGAL (`cheese.off`) | CAD-like block, genus 133 |

The models from `knight.obj` onward were checked before they were added: each one is closed, manifold, a single consistently oriented component, has no zero-area triangles and does not intersect itself. The CGAL repository is GPL/LGPL and does not state a license for each model.

The files were converted to triangle-only OBJ (OFF converted, polygons fan-triangulated, texture and normal data dropped); geometry is unchanged.
