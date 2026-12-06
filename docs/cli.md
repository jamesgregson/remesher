# Command line tool

```
./bin/remesher -input <in.obj> -output <out.obj> [options]
```

Input and output are triangle meshes in OBJ format. Run the tool with no arguments to print the option list. The tool exits with an error if a required option is missing or the input can't be read.

```
./bin/remesher -input meshes/bunny.obj -output bunny_remesh.obj -size 0.01 -feat 180
./bin/remesher -input meshes/fandisk.obj -output fandisk_remesh.obj -size 0.02 -feat 30 -mt
```

## Sizing

| Option | Default | Meaning |
|---|---|---|
| `-size <r>` | 0.02 | Target edge length, as a fraction of the longest side of the bounding box. |
| `-iters <n>` | 10 | Number of remeshing iterations. |
| `-curv <deg>` | 0 | Curvature-adaptive sizing: shorten edges so the surface normal turns at most this much along one edge. 0 gives a uniform edge length. |
| `-maxrefine <r>` | 10 | Curvature sizing never goes below the target length divided by this. |
| `-presplit` | off | Split long input edges before the first iteration. **Problematic; don't use.** |

## Features

Edges with a dihedral angle above `-feat`, and all boundary edges, are kept as sharp features. For smooth models, use `-feat 180` or `-nofeatures`.

| Option | Default | Meaning |
|---|---|---|
| `-feat <deg>` | 45 | Feature angle. |
| `-nofeatures` | off | Don't pick creases from dihedral angles. Only boundaries are features. |
| `-stripwidth <r>` | 0.3 | Judge creases next to thin input triangles across a strip this wide (fraction of the target edge length), so false creases are dropped. 0 turns this off. |
| `-minfeature <r>` | 1 | Drop dangling crease lines, and clusters of creases with no loop, shorter than this fraction of the target edge length. Loops are never dropped. 0 turns this off. |
| `-minloop <n>` | 8 | Never coarsen a closed feature or boundary loop below this many vertices (0: no limit). |
| `-keepboundaries` | off | Don't split or collapse boundary edges. |

## Input preparation

| Option | Default | Meaning |
|---|---|---|
| `-nomerge` | off | Don't merge input vertices with exactly the same coordinates. Merging joins patches that were exported separately. |
| `-noflip` | off | Don't flip edges between coplanar input triangles to remove slivers. |
| `-nocaps` | off | Don't remove input caps (smallest angle under 1°, largest over 150°) that touch creases. |

## Quality steps

All of these are on by default. Each option turns one off.

| Option | Turns off |
|---|---|
| `-noalign` | Flipping diagonals to follow the input's curvature. |
| `-alignangle <deg>` | (default 30) Not a switch: alignment flips may not create angles below this. |
| `-noangleflip` | Flipping non-feature edges to raise the smallest angle after each iteration. |
| `-novalence` | Collapsing edges between two valence-5 vertices. |
| `-nobalance` | Flipping edges to move valence from vertices above 6 to vertices below 6. |
| `-novalence3` | Removing valence-3 vertices. |
| `-novalence4` | Removing valence-4 vertices. |
| `-nofeaturefans` | Collapsing or removing vertices next to features to fix thin triangles there. |
| `-noendprotect` | Refusing splits near the ends of feature lines that would fold the surface. |

## Other

| Option | Default | Meaning |
|---|---|---|
| `-mt` | off | Run the parallel parts on 5 threads. The result is the same, only faster. |
| `-untracked` | off | Project onto the nearest input point anywhere, instead of walking the input surface. |

See [algorithm.md](algorithm.md) for what each step does.

## Sample suite

`run_suite.py` remeshes the sample models in `meshes/` into `output/`, each with its own size, feature angle and iteration count:

```
python3 run_suite.py              # every case
python3 run_suite.py bunny gear2  # selected cases
python3 run_suite.py --list       # list the cases
```
