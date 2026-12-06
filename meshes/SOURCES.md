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

## Thingi10K

The following come from [Thingi10K](https://huggingface.co/datasets/Thingi10K/Thingi10K) (`raw_meshes/<file id>.stl`). They were picked from files whose Thingi10K metadata reports a single closed, manifold, oriented component with no degenerate faces and no self-intersections, and they were checked again after conversion. The STL files were converted to OBJ by merging exactly coincident vertices; geometry is unchanged. Each model is © its author and used under the license shown.

| File | Thingi10K file | Original (Thingiverse thing) | Author | License |
|---|---|---|---|---|
| `mk7_lever_drive.obj` | 44950 | [mk7 ball bearing extruder drive](https://www.thingiverse.com/thing:13727) (`mk7-lever-drive.stl`) | jag | Public Domain |
| `mk7_tension_nut.obj` | 77185 | [mk7 ball bearing extruder drive](https://www.thingiverse.com/thing:13727) (`mk7-lever-drive-tension-nut.stl`) | jag | Public Domain |
| `wankel_housing.obj` | 43850 | [Wankel Rotary Engine Model](https://www.thingiverse.com/thing:13406) | jag | Public Domain |
| `fan_grille.obj` | 1621241 | [Parametric fan grille](https://www.thingiverse.com/thing:11906) | jridley | CC0 |
| `extruder_gear_10t.obj` | 94490 | [My version of the LYMAN FILAMENT EXTRUDER](https://www.thingiverse.com/thing:32667) (`10_tooth.stl`) | bottleworks | CC BY |
| `ball_screw_base.obj` | 235725 | [Threadless Ball Screw](https://www.thingiverse.com/thing:112718) (`ball_screw_8mm_base.stl`) | MSollack | CC BY |
| `motor_cage.obj` | 68653 | [Printable electric motor](https://www.thingiverse.com/thing:22258) (`cage.stl`) | Berend | CC BY |
| `steering_center.obj` | 1458669 | [OpenRC 1:10 4WD Touring Concept RC Car](https://www.thingiverse.com/thing:83024) (`Steering_Center_Piece.stl`) | barspin | CC BY |
| `gripper_gear.obj` | 100077 | [Micro Robot arm (9g Micro Servo)](https://www.thingiverse.com/thing:34829) (`GripperGear.stl`) | bentommye | CC BY |
| `quadruped_hip.obj` | 108618 | [Mini Quadruped](https://www.thingiverse.com/thing:38159) (`hip.stl`) | TheCase | CC BY |
| `robot_base.obj` | 232909 | [1st Printed ESRA Talking Robot](https://www.thingiverse.com/thing:111008) (`Base6_16_13_D.stl`) | pattonsrobots | CC BY |
| `spool_cone.obj` | 842651 | [Universal stand-alone filament spool holder](https://www.thingiverse.com/thing:508896) (`Centerring_and_locking_cone_tip_down.stl`) | CreativeTools | CC BY |
| `speaker_face.obj` | 73736 | [A Dodecahedron Speaker for Desktop Printers](https://www.thingiverse.com/thing:24308) (`1_of_4_-_Face_Module.stl`) | seanmichaelragan | CC BY |
| `flywheel_cap.obj` | 76901 | [Working Oscillating Steam Engine MKI](https://www.thingiverse.com/thing:25624) (`Flywheel_Cap.STL`) | cbabbage | CC BY |
| `venus.obj` | 73464 | [Venus bust](https://www.thingiverse.com/thing:24188) | richgain | CC BY |
| `rabbit.obj` | 76947 | [Two Rabbits](https://www.thingiverse.com/thing:25644) (`stargazing_rabbit.stl`) | pmoews | CC BY |
| `pegasus.obj` | 68382 | [Birth of Pegasus from A. Bourganov](https://www.thingiverse.com/thing:22208) (`pegasus_base.stl`) | Zomboe | CC BY |
| `two_headed_bunny.obj` | 64957 | [Two Headed Bunny](https://www.thingiverse.com/thing:20719) | OpenBuilds | CC BY |
| `octopus.obj` | 69930 | [Classy Octopus](https://www.thingiverse.com/thing:22818) | IWorkInPixels | CC BY |
| `fennec_fox.obj` | 65414 | [Fennec Fox](https://www.thingiverse.com/thing:20748) | Physics_Dude | CC BY |
| `gree.obj` | 101619 | [Gree Sitting](https://www.thingiverse.com/thing:35425) (`Gree-sitting-big.stl`) | macouno | CC BY |
