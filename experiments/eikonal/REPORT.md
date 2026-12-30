# Multigrid, ranks and the smooth direction

The sprint of `docs/SPRINT-eikonal.md`. So far: step G1.

## G1: three multigrid packages on their defaults

**What it is for.** The generator solves one large linear system for each field, and in 3D the direct solver runs out of memory at about a million nodes. Multigrid needs far less, but no page we read says how it does on
cells as thin as ours. So: three packages as they come, before any is tuned.

**In short.** All 116 solves converged and none failed. ML holds up best: in 3D it is 8 times faster than the best direct solve on a ninth of the memory. No package's iterations stay
level on thin cells. In the plane, on thin cells, the direct solve is still the faster.

### What was run

2026-12-29, PETSc 3.26.2 and hypre 3.2.0 in the image. Poisson's field over a wall, between radii 1 and 2: QUAD4, QUAD9 (a quarter of a ring) and HEX8 (a sixth of a shell), three sizes, first cells of 1e-3, 1e-5 and 1e-7. CG to the code's
own tolerance of 1e-13, with its limit of 50 iterations raised to 2000. Beside them CHOLMOD on every mesh, and at 1e-5 PETSc's LU, which the code asks for, where it takes minutes and not hours.

```sh
run="bin/dev python3 experiments/eikonal/multigrid.py"
$run --only 1e-3 --only 1e-7 --only quad9 --only "quad4 128" --only "quad4 512"                  # data/multigrid.txt: up to six at once, 9 minutes
$run --jobs 1 --only "hex8 24 1e-5" --only "hex8 48 1e-5" --only "hex8 96 1e-5" --only "quad4 1024 1e-5"      # data/multigrid-alone.txt: one at a time, 9 minutes
$run --jobs 1 --only "quad4 512 1e-5" --only "quad4 1024 1e-3" --only "quad4 1024 1e-7 ml" --only "quad4 1024 1e-7 cholmod" \
     --only "hex8 96 1e-3 ml" --only "hex8 96 1e-7 ml" --only "hex8 96 1e-7 gamg"                # added to the same file, 4 minutes
```

- Time is assembly and solve on one core. Memory is the most the program had, the mesh included.
- **Side by side a time is too long,** by up to 1.55 times in the plane and about 1.1 in 3D, from the runs that were done both ways. Times below marked ~ are such. Iterations, errors and memory do not depend on it.
- "Alone" means that no other solve ran. A backup service took about one of the 12 cores.

### The plan's table again

First cell 1e-5, one run at a time. [measured] In brackets the probe's number where the plan has one.

| mesh | direct | hypre | ML | GAMG |
|:--|:--|:--|:--|:--|
| HEX8, 15,625 nodes | LU 1.11 s (1.08) | 0.43 s (0.41), 27 iterations (27) | 0.15 s (0.15), 28 (28) | 0.19 s (0.18), 70 (70) |
| HEX8, 912,673 | CHOLMOD 144 s (139), 11.8 GB (11.8) | 118 s (116), 4.45 GB (4.44), 71 (71) | 17.0 s (17.7), 1.30 GB (1.30), 70 (70) | 23.5 s, 2.08 GB, 196 |
| QUAD4, 33,153 | LU ~0.20 s (0.16) | ~0.47 s (0.40), 55 (55) | ~0.30 s (0.26), 56 (56) | ~0.39 s (0.28), 137 (137) |
| QUAD4, 2,100,225 | CHOLMOD 16 s (18), 3.2 GB (3.2); LU 46 s (51), 4.6 GB (4.6) | 28.8 s (29.3), 2.71 GB (2.71), 67 (67) | 22.5 s (24.1), 1.88 GB (1.88), 81 (81) | 26.6 s, 2.09 GB, 204 |

**It comes out again.** Every iteration count is the same, and memory is to a hundredth of a GB. Times are within about 10%, but for the smallest QUAD4 mesh, up to 0.11 s longer here because it ran beside others.
GAMG on the two large meshes is new.

### Thin cells

Iterations on the smallest, the middle and the largest mesh. [measured]

| cells, nodes | first cell | hypre | ML | GAMG |
|:--|:--|:--|:--|:--|
| HEX8: 15,625, 117,649, 912,673 | 1e-3 | 24, 26, 21 | 21, 24, 25 | 55, 61, 54 |
| | 1e-5 | 27, 46, 71 | 28, 47, 70 | 70, 121, 196 |
| | 1e-7 | 23, 42, 73 | 24, 43, 74 | 60, 110, 198 |
| QUAD4: 33,153, 525,825, 2,100,225 | 1e-3 | 12, 9, 11 | 19, 12, 15 | 36, 21, 27 |
| | 1e-5 | 55, 80, 67 | 56, 79, 81 | 137, 199, 204 |
| | 1e-7 | 62, 176, 262 | 69, 153, 225 | 155, 435, 676 |
| QUAD9: the same | 1e-3 | 20, 11, 11 | 55, 35, 27 | 75, 51, 38 |
| | 1e-5 | 69, 101, 108 | 102, 238, 291 | 166, 304, 368 |
| | 1e-7 | 68, 205, 322 | 111, 318, 492 | 173, 509, 814 |

Time and memory on the largest mesh. [measured]

| cells | first cell | hypre | ML | GAMG | CHOLMOD |
|:--|:--|:--|:--|:--|:--|
| HEX8, 912,673 | 1e-3 | ~68 s, 5.3 GB | 9.1 s, 1.3 GB | ~12 s, 2.1 GB | ~152 s, 11.8 GB |
| | 1e-5 | 118 s, 4.5 GB | 17 s, 1.3 GB | 23 s, 2.1 GB | 144 s, 11.8 GB |
| | 1e-7 | ~128 s, 4.4 GB | 17 s, 1.3 GB | 21 s, 2.0 GB | ~158 s, 11.8 GB |
| QUAD4, 2,100,225 | 1e-3 | 8.4 s, 2.4 GB | 9.0 s, 1.9 GB | 9.3 s, 2.1 GB | 16 s, 3.3 GB |
| | 1e-5 | 29 s, 2.7 GB | 22 s, 1.9 GB | 27 s, 2.1 GB | 16 s, 3.2 GB |
| | 1e-7 | ~104 s, 2.8 GB | 54 s, 1.9 GB | ~71 s, 2.1 GB | 16 s, 3.3 GB |
| QUAD9, 2,100,225 | 1e-3 | ~9 s, 2.6 GB | ~12 s, 1.6 GB | ~14 s, 2.7 GB | ~23 s, 3.4 GB |
| | 1e-5 | ~71 s, 3.1 GB | ~80 s, 1.6 GB | ~66 s, 2.7 GB | ~22 s, 3.4 GB |
| | 1e-7 | ~190 s, 3.2 GB | ~130 s, 1.6 GB | ~127 s, 2.7 GB | ~22 s, 3.4 GB |

- **On cells of 1e-3 all three do as multigrid should:** the iterations do not grow with the mesh. On thinner cells they do.
- **In 3D thinness costs a factor of three to four, and then no more.** At the largest size ML takes 25, 70 and 74 iterations: the step is between 1e-3 and 1e-5, and 1e-7 adds little.
- **In the plane it goes on costing.** At the largest size ML takes 15, 81 and 225 on QUAD4, and 27, 291 and 492 on QUAD9.
- **ML** uses the least memory on every large mesh, and is the fastest or close to it. **GAMG** takes two to three times ML's iterations at about half the price each in 3D; it is 1.2 to 1.4 times slower there. **hypre** needs about as few iterations as ML,
  fewer on QUAD9, but in 3D each solve costs 7 times ML's and memory 3 to 4 times.
- **A direct solve does not feel thinness:** its time and memory are the same for all three first cells. In the plane at 1e-5 and thinner it is the fastest on every mesh.

### Growth in 3D

From 15,625 to 912,673 nodes, first cell 1e-5, one run at a time: hypre's time grows as N^1.38, ML's as N^1.16, GAMG's as N^1.18, CHOLMOD's as N^1.58. [worked out from the data] So on defaults hypre would miss bar A2's N^1.3, and
ML and GAMG are inside it; the bar itself asks for two million nodes, which is G3. Bar A3 (faster than CHOLMOD at 912,673 nodes) is met by all three, hypre only just.

### Is it the same field?

- **QUAD4 and HEX8: the error against the exact field is the direct solve's in all four digits printed, on every mesh.** This is what bar A1 would lead to, but it does not prove it: the two fields were not subtracted, since `time_poisson` does not write its field.
- **QUAD9: from the middle size up the digits differ, between the two direct solves as well.** At 2,100,225 nodes and 1e-5 the mesh's own error is 3e-11, and LU and CHOLMOD disagree on it by 0.6% (its root mean square by 1.3%). At 1e-3 the error is 2e-13, which is round-off. **So A1's "a thousandth
  of the mesh's own error" can not be asked there: a direct solve does not meet it against another.** On the smallest QUAD9 mesh, errors 1.5e-8 to 1.7e-6, all agree in every digit.
- The final residual b - A x is up to 4,700 times the direct solve's for multigrid (about the same on the largest QUAD4 mesh at 1e-3), and mostly grows as the first cell shrinks. The stopping test looks at a residual each package has weighted in its own way, so the same tolerance is not the same accuracy.

### Settings proposed for G2

A proposal; nothing here has been run. The options' names are from the packages' own help in the image, and what each does from hypre's and PETSc's pages [read in documentation]. **No page read gives a value for thin cells.**

Why thresholds come first [inferred, from the element's matrix]: in a thin QUAD4 cell a node is tied to its neighbour across the thin side with strength 4, and to the two diagonal ones with 1. In a thin HEX8 cell it is 16, 4 and 1. Coarsening goes well if it follows the strong tie only.
hypre takes a tie for strong from 0.25 of the largest, which is exactly where the diagonals are. ML and GAMG drop nothing by default. Measured against the diagonal of the matrix, as they do, the strong tie is 0.5 and the diagonals 0.125; so 0.08 keeps the
diagonals and 0.15 drops them. The risk is in cells about as tall as long, where the largest tie is only 0.125 in QUAD4 and 0.0625 in HEX8: 0.15 drops them all, and in HEX8 so does 0.08. Where nothing is left, nothing is coarsened.

| | package | options after `-ksp_type cg -ksp_max_it 2000 -pc_type ...` | what it asks |
|:--|:--|:--|:--|
| 1 | ML | `-pc_ml_Threshold 0.08` | do weak ties matter |
| 2 | ML | `-pc_ml_Threshold 0.15` | the diagonals dropped |
| 3 | ML | `-pc_ml_CoarsenScheme MIS` | its other way of coarsening on one rank |
| 4 | ML | `-pc_ml_CoarsenScheme MIS -pc_ml_Threshold 0.08` | both |
| 5 | GAMG | `-pc_gamg_threshold 0.08` | as 1 |
| 6 | GAMG | `-pc_gamg_threshold 0.15` | as 2 |
| 7 | GAMG | `-pc_gamg_aggressive_coarsening 0` | slower coarsening, fewer iterations |
| 8 | GAMG | `-pc_gamg_aggressive_coarsening 0 -pc_gamg_threshold 0.08` | both |
| 9 | hypre | `-pc_hypre_boomeramg_strong_threshold 0.5` | the diagonals dropped |
| 10 | hypre | `-pc_hypre_boomeramg_coarsen_type HMIS -pc_hypre_boomeramg_interp_type ext+i -pc_hypre_boomeramg_P_max 4` | hypre's own defaults today, which PETSc does not use: meant to cut the cost in 3D |
| 11 | hypre | 10 with `-pc_hypre_boomeramg_strong_threshold 0.5` | both |
| 12 | hypre | 10 with `-pc_hypre_boomeramg_agg_nl 1` | cheaper still |

- On five meshes: HEX8 of 117,649 and of 912,673 nodes at 1e-5; QUAD4 and QUAD9 of 525,825 at 1e-7; and HEX8 of 117,649 at 1e-3, to see that nothing is lost on mild cells.
- Then the tolerance, for the best one or two: 1e-6 to 1e-12. `-ksp_rtol` on the command line does take the place of the code's 1e-13 [measured: 7 iterations at 1e-6 and 14 at 1e-10 on a small HEX8 mesh].
- **Left out of the plan's list:** ML's use of coordinates, because PETSc ignores the option unless the program hands it the coordinates, and that is C++ [measured: it is reported as unused]; and ML's number of levels, since its limit of 10 is not what holds it back [inferred].
- **G2 needs a way to subtract two fields** for A1: an option of `time_poisson` that writes its field, a few lines.
