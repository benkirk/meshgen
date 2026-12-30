# Multigrid, ranks and the smooth direction

The sprint of `docs/SPRINT-eikonal.md`. Part G, steps G1 to G4; part E, steps E1 to E7; and part K, several ranks, at the end. **The recommendation at the end of G2 is replaced by the one at the end of G3.**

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

## G2: a dozen settings, and the tolerance

**What it is for.** On thin cells every package's iterations grow. Can its documented settings stop that? And how early may the solve stop and still give the direct solve's field?

**In short.** hypre gains most: with a strength threshold of 0.5 and its newer coarsening it is 6 times faster in 3D than on PETSc's defaults, and needs the fewest iterations of all on thin cells. ML and GAMG are best left alone: a threshold makes them worse.
ML on its defaults is still the lightest in 3D and a little the faster. Bars A1 and A3 are met by both. A tolerance of 1e-10 is enough on QUAD4 and HEX8; QUAD9 needs 1e-12 or 1e-13.

### What was run

2026-12-29, the settings of the table above, unchanged, on its five meshes, and beside them the packages' defaults, CHOLMOD, and in the plane LU. PETSc reported none of the options as unused.

```sh
run="bin/dev python3 experiments/eikonal/tuning.py"
$run                                                                                             # data/tuning.txt: up to six at once, 10 minutes
some="--setting ml --setting hypre-hmis-0.5 --rtol 1e-6 --rtol 1e-8 --rtol 1e-10 --rtol 1e-12 --rtol 1e-13"
$run $some --mesh "hex8 48 1e-3" --mesh "hex8 48 1e-5" --mesh "quad4 512 1e-7" --mesh "quad9 512 1e-7"      # data/tolerance.txt: 1 minute
$run $some --mesh "hex8 96 1e-5" --jobs 1                                                        # data/tolerance-alone.txt: one at a time, 5 minutes
```

(Under bash: zsh does not split `$run` into words.) `time_poisson` now writes its field with `--field FILE`, and the script subtracts it from CHOLMOD's. **A1's number** is the largest difference between the two, over the largest error of CHOLMOD's field against the exact one. The bar is 0.001.

### The settings

Iterations, and time side by side with other runs, so loose. [measured]

| setting | HEX8 117,649, 1e-3 | HEX8 117,649, 1e-5 | HEX8 912,673, 1e-5 | QUAD4 525,825, 1e-7 | QUAD9 525,825, 1e-7 |
|:--|:--|:--|:--|:--|:--|
| ML, defaults | 24, 1.2 s | 47, 1.8 s | 70, 19 s | 153, 10 s | 318, 20 s |
| 1: threshold 0.08 | 33, 1.5 s | 52, 2.0 s | 87, 26 s | 193, 13 s | 302, 20 s |
| 2: threshold 0.15 | 43, 1.8 s | 55, 2.2 s | 93, 28 s | 246, 17 s | 323, 24 s |
| 3: MIS | 24, 1.7 s | 47, 2.2 s | 71, 35 s | 157, 11 s | 318, 22 s |
| 4: MIS, 0.08 | 33, 3.1 s | 54, 2.4 s | 89, 35 s | 214, 15 s | 325, 23 s |
| GAMG, defaults | 61, 2.9 s | 121, 2.2 s | 196, 27 s | 435, 13 s | 509, 20 s |
| 5: threshold 0.08 | 69, 4.1 s | 122, 5.1 s | 202, 160 s | 422, 17 s | 460, 24 s |
| 6: threshold 0.15 | 98, 7.9 s | 137, 15 s | **failed** | 517, 42 s | 541, 115 s |
| 7: slower coarsening | 58, 1.8 s | 117, 2.5 s | 186, 28 s | 402, 17 s | 467, 25 s |
| 8: slower, 0.08 | 69, 26 s | 115, 41 s | **failed** | 382, 44 s | 422, 85 s |
| hypre, defaults | 26, 7.0 s | 46, 8.1 s | 71, 129 s | 176, 31 s | 205, 30 s |
| 9: strength 0.5 | 21, 3.1 s | 36, 3.1 s | 57, 40 s | 94, 7.7 s | 92, 8.6 s |
| 10: HMIS, ext+i, 4 | 33, 2.4 s | 68, 4.0 s | 100, 46 s | 180, 19 s | 298, 33 s |
| **11: 10 with 0.5** | 22, 1.6 s | 38, 2.0 s | 60, 21 s | 95, 7.6 s | 93, 10 s |
| 12: 10, aggressive | 52, 1.9 s | 91, 2.9 s | 151, 36 s | 362, 18 s | 452, 27 s |
| CHOLMOD | 4.1 s | 4.1 s | 163 s | 2.2 s | 1.7 s |

- **The two failures** are GAMG with a threshold on the large mesh: each was stopped by the script's limit of 400 s. They did not run out of memory and did not diverge; what they would have reached is not known.
- **hypre: the reasoning about strong ties held.** A limit of 0.5, over the diagonals' 0.25, cuts the iterations by a fifth to a half, and the memory in 3D from 4.4 to 2.6 GB. The newer coarsening alone costs iterations; the two together give the few iterations of the one at the price of the other, in 2.1 GB.
- **ML and GAMG: it did not.** Dropping weak ties took more iterations nearly everywhere, and GAMG up to 14 times longer. Why was not looked into.
- **Nothing makes the iterations level on thin cells.** Setting 11 still goes from 38 to 60 between the two HEX8 sizes.
- **A correction to G1 and to the plan,** which say that no page read mentions thin cells. PETSc's manual, the chapter on KSP, does: it lists "highly stretched grids or highly anisotropic problems" among what may slow multigrid down and "may not be fixed with parameters in PETSc currently". It gives 0.01 to 0.05 as typical thresholds for GAMG, so our 0.08 and 0.15 were high. [read in documentation]

### The tolerance

A1's number for the two best. Bold: the bar is missed. [measured]

| tolerance | HEX8 117,649, 1e-3 | HEX8 117,649, 1e-5 | HEX8 912,673, 1e-5 | QUAD4 525,825, 1e-7 | QUAD9 525,825, 1e-7 |
|:--|:--|:--|:--|:--|:--|
| ML 1e-6 | **1.8e-3** | **3.2e-3** | **1.9e-2** | **0.41** | **480** |
| 1e-8 | 4.3e-5 | 1.7e-5 | 2.4e-4 | **9.5e-3** | **2.9** |
| 1e-10 | 5.1e-7 | 2.9e-7 | 4.9e-6 | 6.3e-5 | **6.5e-2** |
| 1e-12 | 2.6e-9 | 3.3e-9 | 3.7e-8 | 8.5e-7 | 8.2e-4 |
| 1e-13 | 4.3e-10 | 2.6e-10 | 4.0e-9 | 3.2e-8 | 1.1e-4 |
| hypre, setting 11, 1e-6 | **2.8e-3** | **2.6e-3** | **4.2e-2** | **0.67** | **150** |
| 1e-8 | 2.1e-5 | 2.8e-5 | 1.3e-4 | 8.5e-4 | **46** |
| 1e-10 | 4.9e-7 | 1.4e-7 | 2.4e-6 | 2.4e-5 | **6.5e-2** |
| 1e-12 | 5.6e-9 | 5.0e-9 | 2.0e-8 | 2.0e-7 | **5.9e-3** |
| 1e-13 | 5.8e-10 | 1.8e-10 | 2.0e-9 | 1.8e-8 | 1.2e-4 |

- **QUAD4 and HEX8: 1e-10,** with 16 times to spare on the worst mesh. 1e-8 is too loose for ML on thin QUAD4 cells, and only just enough for hypre.
- **QUAD9: ML needs 1e-12, with almost nothing to spare; hypre needs 1e-13.** The mesh's own error is 2,300 times smaller there than on QUAD4, so the solve has to be that much better. LU's field, for comparison, is 2.7e-5 from CHOLMOD's.
- By decision 7, A1 is not read on meshes whose own error is under 1e-9.

### Against CHOLMOD, alone on the machine

HEX8, 912,673 nodes, first cell 1e-5. [measured, `data/tolerance-alone.txt`]

| solver | tolerance | iterations | time | memory |
|:--|:--|--:|--:|--:|
| ML, defaults | 1e-10 | 43 | 12.2 s | 1.30 GB |
| | 1e-13 | 70 | 18.6 s | 1.30 GB |
| hypre, setting 11 | 1e-10 | 42 | 15.9 s | 2.07 GB |
| | 1e-13 | 60 | 20.4 s | 2.06 GB |
| CHOLMOD | | | 142.8 s | 11.8 GB |

### The bars

- **A1 is met** by ML and by setting 11, by subtracting fields, at 1e-10 on the four meshes of linear cells and at 1e-13 on all five.
- **A2 is not settled here:** it asks for two million nodes, which is G3. Between the two HEX8 sizes at 1e-5 and 1e-13 the time grows as N^1.16 for ML and N^1.15 for setting 11, the smaller size timed side by side.
- **A3 is met:** 12 times faster than CHOLMOD for ML and 9 times for setting 11, at 1e-10.

### What is recommended

**ML on its defaults, with a tolerance of 1e-10 for linear cells and 1e-13 for QUAD9; hypre by setting 11 as the reserve; both to go through G3.** Multigrid is wanted for 3D, and there ML is the faster by a quarter at 1e-10, on two thirds of the memory. In the plane setting 11 is the better, but CHOLMOD beats both there.
Two things could turn it round, and G3 and part K will show them: hypre's iterations grow less on thin cells, and ML is old code that has not been tried on several ranks. The choice is the user's.

## G3: two million nodes, and real shapes

**What it is for.** G1 and G2 used rings and shells of up to 912,673 nodes in 3D. Do the two packages hold at two million, and on the shapes we make meshes for?

**In short.** Yes, both, everywhere. Bars A1, A2 and A3 are met. ML is a quarter faster in 3D; hypre takes a half to a quarter of ML's iterations on the flare and the cone. **ML's makers have retired it, so hypre is now the one recommended.**

### Two million nodes in 3D

HEX8, a tolerance of 1e-10. "hypre" is setting 11 of G2 from here on. [measured, 2026-12-29]

```sh
run="bin/dev python3 experiments/eikonal/tuning.py --reach --setting ml --setting hypre-hmis-0.5 --rtol 1e-10"           # under bash
$run --jobs 1 --mesh "hex8 48 1e-5" --mesh "hex8 96 1e-5" --mesh "hex8 126 1e-5"                 # data/reach-alone.txt: one at a time, 2 minutes
$run --jobs 3 --mesh "hex8 48 1e-3" --mesh "hex8 96 1e-3" --mesh "hex8 126 1e-3" --mesh "hex8 48 1e-7" --mesh "hex8 96 1e-7" --mesh "hex8 126 1e-7"      # data/reach.txt: 2 minutes
```

| first cell | nodes | ML: iterations, time, memory | hypre: iterations, time, memory |
|:--|--:|:--|:--|
| 1e-5, alone | 117,649 | 31, 1.2 s, 0.21 GB | 27, 1.4 s, 0.31 GB |
| | 912,673 | 43, 11.8 s, 1.30 GB | 42, 15.6 s, 2.07 GB |
| | 2,048,383 | 50, 30.3 s, 2.77 GB | 49, 39.4 s, 4.59 GB |
| 1e-3, three at once | 2,048,383 | 18, 19 s, 2.77 GB | 17, 25 s, 4.63 GB |
| 1e-7, three at once | 2,048,383 | 58, 33 s, 2.77 GB | 51, 40 s, 4.56 GB |

- **A2 is met.** Over the three sizes at 1e-5 the time grows as N^1.12 for ML and N^1.16 for hypre, where the bar is N^1.3; between the last two as N^1.16 and N^1.14. Memory grows as N^0.9. A direct solve would want some 35 GB there [inferred, B4].
- A direct solve does not reach this size, so A1 is not read. The error against the exact field goes on falling at order 2.

### Real shapes

The made-up flare and the double cone behind a block, each on the three meshes that its job makes, and in space the box of three walls and a shell. Poisson's field, and the field that the generator follows (0 on the wall, 1 outside).

```sh
bin/dev python3 experiments/eikonal/shapes.py out/baseline            # data/shapes.txt: up to five at once, 3 minutes; the meshes are those of experiments/baseline.sh
```

**The mesh's own error, where there is no exact field.** `shape_solve` cuts every cell into 4, or 8 in space, and CHOLMOD solves on that. What the field changes by at the first mesh's nodes is taken for the mesh's error. On the shell, which has an exact field, this gives 0.48 of the true error
(4.98e-4 for 1.04e-3 at 68,921 nodes), since the outline is not made rounder. So A1 is asked about twice as strictly there. On the cone the change falls only as the cell to the power 0.6 to 0.8, so there it is under half of the true error [inferred].

Times are loose. [measured, 2026-12-29]

| shape, nodes | field | own error | CHOLMOD | ML: iterations, time, A1 | hypre: iterations, time, A1 |
|:--|:--|--:|--:|:--|:--|
| flare, 43,179 | Poisson | 8.9e-8 | 0.14 s | 48, 0.35 s, 5.0e-6 | 19, 0.23 s, 1.6e-6 |
| | generator's | 3.1e-4 | 0.13 s | 40, 0.30 s, 3.8e-6 | 20, 0.22 s, 1.3e-6 |
| flare, 684,873 | Poisson | 1.6e-8 | 2.8 s | 82, 7.9 s, 2.2e-5 | 41, 5.5 s, 6.6e-6 |
| | generator's | 2.3e-5 | 2.8 s | 81, 7.8 s, 5.9e-5 | 43, 5.5 s, 8.2e-5 |
| double cone, 57,276 | Poisson | 9.7e-8 | 0.19 s | 61, 0.59 s, 2.4e-6 | 15, 0.29 s, 9.3e-8 |
| | generator's | 1.9e-3 | 0.22 s | 49, 0.47 s, 8.4e-7 | 15, 0.27 s, 6.7e-8 |
| double cone, 908,901 | Poisson | 3.3e-8 | 3.8 s | 87, 11 s, 6.7e-6 | 28, 6.1 s, 3.3e-7 |
| | generator's | 8.3e-4 | 3.5 s | 80, 11 s, 1.4e-6 | 27, 5.6 s, 2.9e-7 |
| box of three walls, 68,921 | Poisson | 1.7e-4 | 2.7 s | 14, 0.54 s, 1.7e-7 | 14, 0.68 s, 3.4e-7 |
| shell, 68,921 | Poisson | 5.0e-4 | 2.3 s | 13, 0.55 s, 7.2e-7 | 14, 0.72 s, 4.7e-7 |
| | generator's | 3.6e-4 | 2.3 s | 13, 0.54 s, 2.5e-6 | 14, 0.69 s, 6.7e-7 |

- **A1 is met on every shape, by both,** with 12 times to spare or more; the middle and smaller meshes left out of the table are in the data. 72 solves, none failed.
- **On the flare and the cone hypre takes a quarter to a half of ML's iterations** and is the faster; CHOLMOD beats both, as before in the plane.
- **The generator's field can not be asked for on the box:** its outer sides touch its walls, and the nodes they share would have to be 0 and 1. The shell stands in for it.
- **Our real shapes are all in the plane so far.** In 3D only smooth or square shapes were tried, on first cells of 0.0025 to 0.01 for the box and the shell of this part.

### Found on the way

`solve_laplace` asks for the mesh's first cell again for every cell (`src/field.C`, line 108). On a mesh whose first numbers are empty, as after cutting cells, each asking steps over all the empty places: 27.3 s in place of 0.78 s on the flare's 171,717 nodes. `shape_solve` closes the gaps. No job of ours cuts cells.
The lookup belongs before the loop; it is left for G4, which changes that function.

### The bars

| bar | result |
|:--|:--|
| A1, the same field | met by both, on rings, shells, the box, the flare and the cone |
| A2, two million nodes, N^1.3 | met: N^1.12 and N^1.16 |
| A3, faster than CHOLMOD at 912,673 nodes | met: 12 and 9 times |
| A4, a finding | iterations, time and memory by first cell, on QUAD9, and in the plane: in G1 and G2, and above in 3D |
| A5, the default untouched | nothing in `src/` has changed |

### What is recommended now

**hypre by setting 11, with 1e-10 on QUAD4 and HEX8 and 1e-13 on QUAD9.** This is not what G2 said. What changed it:

- **ML has no future.** Trilinos 17.0.0, of 2026-02-10, lists Epetra and ML among the packages removed. [read in its release notes, github.com/trilinos/Trilinos] They "were archived and removed from the main Trilinos repository on GitHub by the end of 2025"; MueLu replaces it. [read in a paper: "Trilinos: Enabling Scientific Computing across Diverse Hardware Architectures at Scale", arXiv:2503.08126v2]
  PETSc's page on PCML still documents it and says nothing of this; for MueLu PETSc has no preconditioner, and our image does not have it. A choice named in our code would rest on it.
- **hypre is steadier:** fewer iterations on the shapes that are ours.

**What it costs:** in 3D about 30% more time and two thirds more memory than ML, at two million nodes 39 s for 30 s and 4.6 GB for 2.8. ML can still be had by PETSc's options while the image has it. The user chose hypre, with GAMG to fall back on (decision 9).

## G4: multigrid by name in the code

**What it is for.** So far multigrid was had by PETSc's options, for a whole program. Now a caller can ask for it for one solve, and whoever does not ask gets what they had.

`solve_laplace`, `solve_field` and `solve_poisson` take a last argument, `Solver::direct` unless given (`src/field.h`). `Solver::multigrid` is hypre by setting 11, with conjugate gradients, a tolerance of 1e-10 on linear cells and 1e-13 on QUAD9, and at most 1000 iterations; past that it throws, as the direct solve does.

- **Options on the command line come after it.** `-pc_type gamg` takes GAMG, on its defaults, in hypre's place: 119 iterations for hypre's 33 on QUAD4, 131,841 nodes, 1e-5. That is the fallback; it has no code of its own.
- **hypre's settings reach no other solve.** PETSc takes them as options only, so they go into a list of their own that is read once and dropped.
- `time_poisson` asks for it with `--multigrid`. [measured, 2026-12-29: on HEX8, 117,649 nodes, 1e-5, the field is that of setting 11 by options, bit for bit, and PETSc's description of the solver is the same]

```sh
bin/dev build/test/cxx/test_field "multigrid and the direct solve"
bin/dev build/experiments/time_poisson quad4 256 1e-5 --multigrid -pc_type gamg -ksp_converged_reason
```

**The test** solves both fields on the three cell types with first cells even, of 1e-3 and of 1e-5, by hypre, GAMG and directly. A1's number is at most 1.2e-5, where the bar is 1e-3. It also checks that a direct solve after multigrid gives the bits it gave before.

**The slow lookup of G3 is gone:** the first cell is looked up once. The flare with its cells cut takes 0.83 s with no gaps closed, for 27.3 s before, and `shape_solve` no longer closes them.

**A5 is met.** Every job's tables and meshes are the baseline's: 75 files here and 56 outside this repository, the meshes bit for bit. All tests pass, 67 in C++ and 25 in Python.

## E1: the linear form of the smoothed eikonal

**What it is for.** The exact direction to the wall jumps at a corner. The cheapest direction that turns smoothly comes from one linear solve: e^2 lap(w) = w, with w = 1 on the wall. Then d = -e ln w is a smoothed distance, and the way w falls is its direction. e is a
length: how far the smoothing reaches. This step asks whether we solve that equation rightly, and how small e can be. It does not ask yet how good the direction is on our shapes (E3).

**In short.** It is solved rightly: S1 is met. What limits e is the cells, and not the digits, as the plan had feared: e must be at least about half the distance that a linear cell spans, and a quarter for QUAD9, or w turns negative and has no logarithm. At twice that e, d is off by 1 to 6% of the gap on linear cells and by 1% on QUAD9.

### What is in the code

- `solve_laplace` takes a last argument, `decay`: lap(phi) - decay phi = -source. Not given, the bits are the old ones (A5, below). `solve_smoothed` asks for w (`src/field.h`).
- `smoothed_distance` (`src/recover.h`) makes d and the direction of w, its gradient and e. **A node where w is not over 0 gets an infinite distance and no direction, and is counted,** in `lost`.
- With a decay, multigrid's tolerance is 1e-40.

### S1: against exact fields

2026-12-29. e = 0.25, a gap of 1, the direct solve, three refinements: over a flat wall on waved cells, a ring with askew cells and a sixth of a shell, the wall inside and outside, no flux through the other side. The test checks each exact field against its equation first. [measured]

```sh
bin/dev build/test/cxx/test_field "the smoothed eikonal"
```

| cells | orders of w, root mean square | of d | of w, largest error | of d |
|:--|:--|:--|:--|:--|
| QUAD4 | 1.97 to 2.05 | 2.00 to 2.15 | 1.99 to 2.16 | 2.00 to 2.16 |
| HEX8 | 1.95 to 2.13 | 2.00 to 2.16 | 1.96 to 2.16; on the shell with the wall inside 1.46 to 1.58 | 1.88 to 2.17 |
| QUAD9 | 3.68 to 3.99 | 3.64 to 4.00 | 3.03 to 3.98 | 2.95 to 3.99 |

**S1 did not say which error it means,** and it matters in two places:

- **HEX8 on the shell, wall inside, w's largest error:** order about 1.5. It is at the corner of the piece, where three cells meet. The mean, d, and the flat wall's largest error have order 2. B4 saw the same place lag for Poisson's field, but less (1.85 to 1.90, with the wall outside).
- **QUAD9 over the flat wall, d's largest error:** 2.95 and 2.96 on the two finest meshes. It tends to 3 and is not over it; the mean's order is 3.8 to 3.9.

The test holds the mean to S1's numbers. It holds the largest to them too, but for these two, where it asks 1.4 and 2.9. QUAD9's sequence starts at 64 spacings: from 32 to 64 the orders are as low as 2.3, on cells wider than e.

The user has since settled it: S1 is judged by the mean (decision 11 of the plan).

### How small e can be

```sh
bin/dev experiments/eikonal/linear_form.sh > experiments/eikonal/data/linear_form.txt       # 1 minute 13 s: 23 meshes, 90 lengths e
```

What decides is how many e the distance changes by across one cell, at its worst. A gap of 1; the largest error of d, by the direct solve. [measured]

| a cell spans | linear cells: d off by | QUAD9: d off by |
|:--|:--|:--|
| 0.4 e | 0.005 | 0.00001 |
| 0.9 to 1.3 e | 0.014 to 0.06 | 0.0005 to 0.0007 |
| 2 to 2.2 e | 0.13 to 0.19 | 0.007 |
| 3 to 3.5 e | w is lost | 0.026 to 0.036 |
| 4 to 5 e | w is lost | 0.08 to 0.13; lost on one mesh of five |
| 6 e and more | w is lost | w is lost |

- **What fails first is w's sign.** Linear cells: no node lost on any mesh up to 2.22 e, the first at 2.23, and all from 2.46 on. In one dimension the bound is the square root of 6, 2.45. QUAD9: none to 4.06, the first at 4.11, all from 6.1.
- **It is not only far from the wall.** On waved cells w is lost from the second layer up, where cells along the wall are too long for e.
- **Long before that d is off.** The error adds up from cell to cell, so it is largest furthest out.
- **The digits do not limit it. The plan said they would, at about 30 e.** The direct solve keeps w right in proportion however small it is: at 333 e, with w down to 3e-161, no node is lost and d's error is what the cells give. Each value comes from its neighbours' by sums that hardly cancel. [inferred; the numbers are measured]
  At about 700 e w is under the smallest double, as the plan has it.
- **The direction's length vanished at 354 e:** the square of w's gradient is under the smallest double there. A test found it. `smoothed_distance` now divides by w first.

### The tolerance

A1's measure: multigrid's d less the direct one's, over the mesh's own error. The bar is 1e-3. No node lost by the direct solve. [measured]

| mesh, nodes | furthest | 1e-10 | 1e-13 | 1e-20 | 1e-30 | 1e-40 |
|:--|:--|:--|:--|:--|:--|:--|
| QUAD4 thin, 33,153 | 33 e | 0.7, 11 nodes lost | 1e-2 | 2e-8 | 4e-13 | 4e-13 |
| QUAD4 thin, 296,065 | 50 e | 13, 2533 lost | 4, 37 lost | 5e-5 | 1e-12 | 1e-12 |
| | 67 e | 6, 11068 lost | 6, 7718 lost | 0.6 | 1e-7 | 5e-10 |
| | 100 e | 3, 19268 lost | 4, 16328 lost | 3, 8541 lost | 1, 4589 lost | **9e-3** |
| QUAD9 thin, 131,841 | 67 e | 1, 1928 lost | 1, 1935 lost | 1e-3 | 2e-11 | 2e-11 |
| QUAD4 waved, 66,049 | 200 e | 1 | 0.7 | 0.2 | 3e-2 | 6e-4 |
| | 333 e | 0.3, 14959 lost | 0.3, 14255 lost | 0.4, 12958 lost | 0.3, 6980 lost | **0.3, 4956 lost** |

"Thin" is a first cell of 1e-5.

- **1e-40 it is.** The tolerances of part G are wrong here: they lose nodes that the direct solve keeps. 1e-40 costs about twice the iterations of 1e-20 (120 for 65 on the 296,065 nodes, 4.4 s for 2.7) and is good to 67 e on every mesh.
- **Its own limit is near 100 e on thin cells.** There 1e-60 and 1e-80 do no better than 6e-3, with PETSc's floor of 1e-50 taken away. Past it, take the direct solve.
- hypre's setting 11 needs no change: a small e makes the solve easier. On 912,673 nodes in 3D it was not tried.

### The direction

Degrees off over a flat wall on waved cells, up to 0.7 of the gap: root mean square, and largest. e = 0.05. [measured]

| mesh | from w, by elements | from w, by least squares | from d, by elements | from d, by least squares |
|:--|:--|:--|:--|:--|
| QUAD4, 4,225 nodes | 0.19, 1.5 | 0.57, 3.4 | **0.07, 0.13** | 0.07, 0.13 |
| QUAD9, 4,225 | 0.31, 0.87 | 0.08, 0.87 | 0.03, 0.32 | **0.02, 0.29** |
| HEX8, 4,225 | 1.6, 6.8 | 4.1, 10 | **0.60, 1.05** | 0.59, 1.04 |

- **Take the direction from d and not from w.** They are the same direction, but w falls by e-folds within a cell and d is nearly straight. It is 2.6 to 11 times closer in the mean, by elements. It needs a mesh with no node lost. The function takes a gradient of w, as planned; the probe has both, and E3 should use d's.
- On the shell the largest error, 3.5 to 10 degrees and of order 1, is on the wall at the piece's corners: the direction of one flat facet there. It is no error of w's.
- **Near a side with no flux the direction is of nothing,** as Poisson's is. E2 is about that.

### What the linear form can and can not do

`closed_forms.py` repeats two of the plan's closed forms, with no mesh. [measured; `data/closed_forms.txt`]

- **It can** give a smooth distance and direction by one symmetric solve, on thin cells too, in the plane and in space. By the direct solver it costs what Poisson's field does. [inferred: the same matrix pattern]
- **It can not give the true distance over a curved wall.** Near a circle of radius 1, d is too long by 4.9% for e = 0.1, 1.5% for 0.03 and 0.5% for 0.01; near a sphere twice that. A nose has to be large against e.
- **It can not reach a side with no flux rightly:** over a flat wall d is short there by e ln 2, 7% of the gap for e = 0.1.
- **It can not have one e that suits the whole mesh.** The outer cells, which are the largest, set the smallest e, and the wall then gets the same one. That is what the nonlinear form (E4) is for.

**A5 is met:** every job's tables and meshes are the baseline's, 75 files here and 56 outside this repository. All tests pass, 67 in C++ and 25 in Python.

## E2: what to ask of the outer side

**What it is for.** The smoothed distance of E1 is wrong near the outer side, where the shock is, because nothing right is asked of it there. An equation of this kind needs one statement on every side of the mesh. This step tries four, first where the answer is known in closed form and then on meshes.

**In short.** Give the exact slope: dd/dn = n . (exact direction), n being the side's normal out of the mesh. **E3 should use it.** It is the only one of the four that is right for a curved wall and for a tilted outer side alike. S2 is met. It costs no more to solve, and its matrix stayed positive definite in every run. Its one weak place is where a corner's bisector meets a tilted outer side.

### The four ways

| | asked of the outer side | what it does |
|:--|:--|:--|
| 1 | no flux: dd/dn = 0 | the direction runs along the side. Off by 90 degrees less the tilt; d short by e ln 2 at any tilt |
| 2 | the exact distance | right over a flat wall. Over a curved one d must drop back to the exact value within a layer about e thick, and its slope there is wrong however small e is |
| 3 | dd/dn = 1 | right where the side is parallel to the wall; off by more the more it is tilted |
| 4 | **the exact slope** | right over a flat wall at any tilt, and over a curved one but for a part that goes with e |

Tilt is the angle between the side's normal and the exact direction.

### What is in the code

- `solve_laplace` takes a last argument, `leaving`: side sets where dphi/dn = -rate (n . along) phi. It is a term in the matrix, which stays symmetric. Not given, the bits are the old ones (A5, below).
- `solve_smoothed` takes the outer side sets and the exact direction by node number. With no direction it is way 3.
- `coming_in` counts the sides where the exact slope is negative.
- Way 2 needs no code in the library: the probe asks `solve_laplace` for it.

### From closed forms

```sh
conda-env-c9294c14e294/bin/python experiments/eikonal/closed_forms.py > experiments/eikonal/data/closed_forms.txt
```

**The plan's table comes out again:** d's slope at the outer side by way 2, as e goes to 0, where 1 is right. A negative slope points back at the body. [measured, from the formula; e = 0.001 agrees to 0.001]

| outer side at | circle | sphere |
|:--|--:|--:|
| 2 | 0.41 | 0 |
| 4 | 0 | -0.50 |
| 6 | -0.18 | -0.67 |

**Degrees the direction is off at a tilted side, for small e,** and in brackets at a depth of e. Way 4 is 0 throughout. [measured, from the formula]

| tilt | 1, no flux | 3, dd/dn = 1 | 2, circle of radius 1, side at 2 | 2, sphere, side at 2 |
|:--|--:|--:|--:|--:|
| 15 | 75 (4.7) | 0.5 (0.1) | 18 (1.8) | 75 (4.7) |
| 30 | 60 (9.5) | 3.4 (0.6) | 24 (3.8) | 60 (9.5) |
| 45 | 45 (14) | 9.7 (2.4) | 23 (5.8) | 45 (14) |
| 60 | 30 (15) | 19 (6.5) | 17 (7.0) | 30 (15) |

**The corner,** 30 degrees of compression with nothing beyond. The plan's numbers came from a solve by differences; here they come from an exact integral, which is checked against the wall's value (to 3e-8) and against its equation (to 4e-5).

| distance from the point | nine tenths of the turn takes | d on the bisector is short by |
|:--|--:|--:|
| e | 114 degrees | 17.1% |
| 3 e | 81 | 9.9% |
| 10 e | 42 | 4.7% |
| 30 e | 19 | 2.1% |
| 100 e | 6.4, a band 11 e wide | 0.7% |

The plan had 114, 80, 41 and 19. Its fan near the point, and its band further out, both stand.

### S2: a flat wall, a tilted outer side

```sh
bin/dev build/test/cxx/test_field "the slope outside"
```

d = y is the answer. The top is level, or tilted by 30 and by 60 degrees (45 for HEX8, whose top also tilts by 0.3 across); the ends are upright, or lean over by 26.6 degrees so that the right end's slope is -0.45. Askew cells, three meshes each, root mean square. [measured]

| cells | e | orders of w | of d |
|:--|:--|:--|:--|
| QUAD4 | 0.25 | 1.99 to 2.00 | 2.00 to 2.07 |
| QUAD9 | 0.25 | 3.58 to 3.90 | 3.61 to 4.01 |
| HEX8 | 0.5 | 1.98 to 2.00 | 2.02 to 2.14 |

**S2 is met for the linear form.** The test's meshes were chosen after a first run with coarser ones missed d's bar in seven checks, all with the top at 60 degrees. There a cell spanned about e or more: w had order 2, and d's order came down towards 2 from above, or w was lost.
HEX8 at 60 degrees with e = 0.5 gave orders of d of 2.20 and 2.12 with upright ends, and 2.32 and 2.18 with leaning ones. So for that case the bar is met on the finer pair only.

### On meshes

```sh
bin/dev experiments/eikonal/outer_side.sh > experiments/eikonal/data/outer_side.txt       # a minute and a half: 32 runs
```

Each way is held against d with nothing beyond: the same mesh carried on for as far again. So the mesh's own error is in both. Degrees between the two directions at the outer side's nodes, root mean square and largest, at e = 0.1. [measured]

| shape | tilt, at most | 1, no flux | 2, distance | 3, dd/dn = 1 | 4, exact slope |
|:--|--:|:--|:--|:--|:--|
| ring, side at 6 | 0 | d has no slope | **180**, 180 | 0, 0 | 0, 0 |
| shell, side at 4 | 0 | d has no slope | **180**, 180 | 0, 0 | 0, 0 |
| flat, 30 degrees, QUAD9 | 30 | 61, 170 | 0.1, 0.6 | 3.2, 3.3 | 0.1, 0.6 |
| flat, 60 degrees, QUAD9, finest | 60 | 30, 125 | 0.0, 0.4 | 18, 19 | 0.1, 0.9 |
| ellipse in a circle, QUAD9 | 19.5 | 74, 85 | 17, 28 | 0.3, 0.6 | 0.3, 0.5 |
| corner, side square to the bisector | 15 | 76, 87 | 1.5, 6.2 | 0.4, 0.5 | 0.1, 0.6 |
| corner, side tilted, finest | 30 | 63, 88 | 2.9, 15 | 2.3, 3.4 | 0.6, 7.4 |

- **Way 4 is best or level with the best in the root mean square,** to a tenth of a degree. In these cases its d is off by 0.0001 to 0.015 e, and way 1's by about 0.7 e.
- **Its largest error is at a corner's bisector on a tilted side: 7 degrees.** The exact direction jumps there, so the slope that is given jumps too. Refining does not remove it (5.9 degrees on the coarser mesh, 7.4 on the finer). It is a finding of the method and not of the mesh, and it is over 1 degree only within 0.4 e of
  the side. The exact direction itself turns by 30 degrees there.
- **Way 3 is a fair second** where the tilt is small: up to 19.5 degrees it is as good. It needs no exact direction. At 30 degrees it is 2 to 3 degrees off along the whole side.
- **Way 2 brings the corner's jump back** at the outer side, besides its trouble over curved walls. On linear cells it also fights the mesh's own error: over a flat wall, where it should be exact, it is 2.2 degrees off on 64 spacings and 0.6 on 128.
- **At 60 degrees way 4 needs cells that are small against e.** Its largest error is 36, 4.7 and 0.9 degrees on 64, 128 and 256 spacings of QUAD9.
- **The slopes on the ring are the formula's to 0.002** for e of 0.3 and 0.1 (0.449 for 0.447, 0.022 for 0.021, -0.168 for -0.167), and to 0.02 for e = 0.03, where cells are larger against e. **On the shell they are off by more:** at e = 0.1, about -0.37 for -0.475 with the side at 4, and 0.13 for 0.050 at 2. Two causes were looked at. The slope is
  taken from one side, and halving the layers brings it 0.026 closer; and the wall is made of flat facets, 12 across: with 6, 12 and 24 of them d is short of the formula by 0.137, 0.031 and 0.003 e, with the side at 2. With 24 the slope is 0.11 for 0.050. The shell's signs and order of size are the table's; its digits are not reached.
- **The corner on a mesh is the integral's:** 17.1%, 9.9% and 4.75% short on the bisector at e, 3 e and 10 e.
- **Multigrid gives the direct solve's d** to 1e-8 e or better in every run where w is not lost.

### Negative slopes, and the matrix

The plan feared that a negative slope would cost the matrix its positive definiteness, and conjugate gradients with it.

- **No outer side of any shape here has one.** At the ends of a piece there are a few, all from nodes on the wall itself, where the direction is an average of the piece's own facets: -0.075 at most, on the shell's 12 facets. It halves with the cells, and w is given at those nodes anyway. [measured]
- **Nor should there be many elsewhere.** The exact direction at a point runs along the straight line from the nearest wall point. If that line stays inside the mesh, it can only go out through the side where it ends. So a negative slope needs a line that leaves the mesh and comes back, as with a hollow outer side. [inferred; E3 counts them on our shapes]
- **Negative slopes do no harm over a convex body.** With u = exp(-d/e), d the exact distance, and w = 0 on the wall, the matrix's quadratic form is the integral of u^2 |grad(w/u)|^2 plus that of w^2 lap(d) / e. Over a convex body lap(d) is not negative, so the form is positive, whatever the slope's sign. [worked out by hand] At a compression corner lap(d)
  is negative along the bisector and the argument does not hold; there Cholesky's answer is what we have.
- **Measured:** CHOLMOD's Cholesky, which stops at a matrix that is not positive definite, solved every case. That includes ends leaning by 30, 60 and 75 degrees with d = y asked for, so slopes of -0.5, -0.87 and -0.97. As a check that it can say no, four times those slopes were given, and it stopped.
- **An arm that failed:** with the ends leaning by 75 degrees ways 1, 2 and 3 lose w at 1295 to 1719 nodes. They have no flux through the ends, which is wrong there, and the cells are long. Way 4 loses none.

### For E3

- Use way 4 on every side that is not wall. A plane of symmetry then gets no flux without being named.
- It needs the exact direction first, which `mesh_distance` has.
- Where the wall itself ends at an exit plane, the exact direction beyond the end runs along that plane, whatever the body would have done next. Way 4 takes that over, and is no better there than the exact direction. [inferred]
- Look at the outer side where a corner's bisector meets it.

**A5 is met:** every job's tables and meshes are the baseline's, 75 files here and 56 outside this repository. All tests pass: 84 in C++ and 25 in Python. The C++ number rose from 67 because the field's 18 groups, one of them new, are now run as tests of their own, side by side.

## E3: how good the linear form's direction is on our shapes

**What it is for.** E1 and E2 got the equation solved rightly. This step lays its direction beside the exact one and Poisson's, on the shapes of B4's finding P4, with the exact slope asked for on every side that is not wall.

**In short.** On the made-up flare the new direction is over 5 degrees from the exact one on about 1% of the area; Poisson's is on 50%. It is within a degree or so nearly everywhere, the outer side included. What is left is a narrow band at a corner, which is what it is for, and two strips at a nose that is small
against e, which it is not. **Take the direction only and keep the exact distance:** the smoothed distance is wrong by up to a factor of 2 at the flare's nose.

### What was run

2026-12-30. `compare_poisson` and `pictures.py` gained the new column. Without the new argument they print what they did, to the byte. e is given as a part of the furthest distance from the wall. [measured]

```sh
bin/dev experiments/b4-wall-distance/compare_poisson.sh out/baseline out/smoothed smoothed > experiments/eikonal/data/compare.txt       # meshes from experiments/baseline.sh; 25 s
conda-env-c9294c14e294/bin/python experiments/b4-wall-distance/pictures.py out/smoothed                                                  # the four pictures
bin/dev build/experiments/compare_poisson sphere 127 smoothed 0.05 --multigrid > experiments/eikonal/data/compare-large.txt              # alone on the machine, 2 minutes
```

### S5: against the exact direction

Parts of the mesh, by area or volume, where the direction is over 5, 10 and 20 degrees from the exact one. Over 45 degrees the smoothed one is nowhere.

| shape, nodes | Poisson | smoothed, smallest e with no node lost and a cell spanning under 2 e | smoothed, e = 5% |
|:--|:--|:--|:--|
| circle, 66,048 | 0, 0, 0 | 2%: 0, 0, 0 | 0, 0, 0 |
| ellipse, 66,048 | 41%, 21%, 10% | 2%: 0, 0, 0 | 0, 0, 0 |
| sphere, 68,921 | 0, 0, 0 | 5%: 0, 0, 0 | 0, 0, 0 |
| corner of 30 degrees, 74,305 | 47%, 25%, 5.2% | 1%: 3.1%, 0.8%, 0 | 11%, 4.4%, 0 |
| three walls, 68,921 | 79%, 64%, 41% | 5%: 28%, 19%, 5.7% | 28%, 19%, 5.7% |
| made-up flare, 171,717 | 50%, 34%, 20% | 1%: **0.9%, 0.3%, 0.0%** | 3.3%, 1.4%, 0.0% |
| made-up double cone, 227,851 | 66%, 49%, 28% | 1%: **2.3%, 0.4%, 0.0%** | 13%, 2.7%, 0.0% |

![The flare's corner: each direction, and its angle to the exact one](figures/flare-corner.png)

![The flare's nose](figures/flare-nose.png)

![The whole flare: angles, and distances against the exact one](figures/flare-whole.png)

![Three walls, on the plane z = 0.51](figures/three-walls.png)

- **At the corner it does what was wanted.** The most that a direction turns along one cell's edge on the flare, by height over the wall as a part of the furthest:

  | height | exact | Poisson, anywhere | smoothed, e = 0.5% | 1% | 2% | 5% |
  |:--|--:|--:|--:|--:|--:|--:|
  | under 0.1% | 15 | 14.9 | 15.0 | 15.0 | 15.0 | 14.9 |
  | 1% to 10% | 30 | 99 | 12 | 11 | 9.5 | 8.3 |
  | 10% to 30% | 30 | 3.1 | 6.4 | 4.2 | 3.1 | 2.2 |
  | 30% to 60% | 30 | 19 | 5.4 | 3.1 | 2.1 | 1.3 |

  Every one of the smoothed direction's is at the corner. On the finest flare, 684,873 nodes, the 1% column is 6.9, 2.3 and 1.6 from the second row down.
- **At the wall itself nothing smooths it.** In the lowest layers it turns by 15 degrees from the corner's node to the next, as the exact one does. The wall turns there, and any direction from it must.
- **The outer side is right.** Beyond 60% of the height half of the flare's nodes are within 0.3 degrees and 95 in 100 within 3 at e = 1%, where Poisson's are 26 and 72 degrees off. The corner's band is the rest.
- **The nose is its weak place.** At the flare's leading edge, which is small against e, the direction is up to 18 degrees off at e = 1%, 27 at 5% and 32 at 20%, along the two lines where the edge's round part meets its straight sides. At the double cone's blunt tip it is up to 35, in the lowest layers; Poisson's is 37 there. The exact direction has nothing wrong
  at a nose: a smooth one only loses there.
- **The distance is not to be used.** At e = 1% it runs from 0.76 of the exact one in the corner to 2.0 times it at the flare's nose, and to 8.7 times at the cone's tip. The exact one is at hand.
- **Three walls:** better than Poisson's by far, but the bands are as wide as 12 e, and at e = 5% they take over a quarter of the box.
- **Negative slopes:** none on the flare, the corner, the box, the ellipse or the circle. On the double cone 1 side of 1774 has one, at the tip's node on the wall. On the sphere 160 of 8000, all at the piece's ends, -0.02 at most. This is what E2 expected.

### S6: how small an e

- **w's sign fails first, as in E1.** No node is lost up to 2.16 e in a cell (the flare, on two levels); the first at 2.34 (the box, one node), and many from 2.9 on.
- **The outer cells decide.** So on the flare e can be 1% of the furthest on level 0, 0.5% on level 1 and 0.3% on level 2.
- **The smallest is not the best.** At 2.2 e in a cell the distance is up to 9% too long far out, by the mesh's own error, and the corner's turn is spread over few cells. **An e of about what the largest cell spans** gives errors under a degree and a turn of 3 to 4 degrees a cell.

### S7: time and memory

| nodes | exact search | Poisson | smoothed | |
|:--|--:|--:|--:|:--|
| flare, 684,873, QUAD4 | 0.36 s | 3.7 s | 2.7 to 2.9 s | direct, others running beside it |
| sphere, 2,097,152, HEX8 | 8.2 s | 25 s | 55 s, e = 5% | multigrid, alone; 5.0 GB for all three |

The smoothed direction needs the exact one first, so its cost comes on top. Multigrid takes longer for it than for Poisson's field because its tolerance is 1e-40 and not 1e-10. **Corrected in E4:** this row first said 14.2, 58 and 98 s. Something else must have had the machine then: the same command, run again, gives the times above, and the search's agrees with B4's 8.3 s.

### What it says for E4

One e has to serve the nose, about 0.1 mm in radius, and outer cells that span a third of a millimetre on level 1. That is the compromise that a growing e is meant to end: small at the nose, large far out. The gain to be had is the two strips at the nose; at the corner the turn should become a fan all the way out [inferred]. Everywhere else the linear form is already within a degree.

No job uses what changed here, and no file under `src/` did, so A5 was not run again. All tests pass, 84 in C++ and 25 in Python, six at once.

**A crash that is not ours.** With eleven tests at once one program crashed as it started. The crash was caught again, 5 times in 440 starts, each time in the same place: inside `MPI_Init`, where MPI's library UCX sets up its shared memory, before any code of ours. With `UCX_TLS=self`, which turns that memory off, there was none in 660. Six at once has not shown it.

## E4: the nonlinear form, whose smoothing grows with the distance

**What it is for.** The linear form has one length e for the whole mesh. The nose wants a small one and the outer cells a large one. Solved for d itself, |grad d|^2 - e lap(d) = 1, the equation lets e be small at the wall and grow with d.

**In short.** It works, on every shape, in 3 to 5 steps of Newton's method. With e = 5% of the distance the direction round the flare's nose is within 7 degrees of the exact one, where the linear form was up to 18 off, and the corner's turn opens as a fan. The largest angle anywhere on the flare is 15 degrees: half
the corner's turn, on its bisector, which any smooth direction has. The distance is good too, within 14%. It costs about as much as the linear form in 3D, and several times as much in the plane.

### What is solved

- **e = sqrt(floor^2 + (eps d)^2)**, and not the larger of the two as the plan had it. The equation holds the slope of e, and where that jumps Newton's method came to a stand: 50 steps and no answer. The square root has the same two ends and no jump. [measured]
- **Newton's method** is PETSc's SNES, from the exact distance, with the exact slope on every side that is not wall (decision 12). It stops when the miss is 1e-12 of what a source of 1 would be, plus what rounding leaves of the terms that cancel. Without that second part, large eps on thin cells "failed" at a miss
  of 1e-14 which no step could lower.
- **Each step** is a direct solve (UMFPACK), or GMRES with multigrid: `Solver::multigrid`, as for the other solves. hypre's usual smoother fails where e is small against the cells, since the equation is then mostly transport. An incomplete factorisation as the smoother of the two finest levels does not.

```sh
bin/dev ctest --test-dir build -R nonlinear                                                                                             # S2, S3 and the matrix
bin/dev experiments/b4-wall-distance/compare_poisson.sh out/baseline out/growing growing > experiments/eikonal/data/compare-growing.txt    # 40 s
conda-env-c9294c14e294/bin/python experiments/b4-wall-distance/pictures.py out/growing
bin/dev build/experiments/compare_poisson sphere 127 growing 0.02:0.05 --multigrid > experiments/eikonal/data/compare-growing-large.txt   # alone, 2 minutes
```

### S2 and S3: against exact fields [measured]

- **One length e:** the linear form's exact fields, flat, wall inside and wall outside, at order 1.98 to 2.18 for d on QUAD4 and HEX8 and 3.6 to 4.3 on QUAD9. S3 is met. HEX8 starts from 16 cells, not 8: on 8 and 12 the order was 2.56 and then 2.30, still falling towards 2.
- **A growing e:** no closed form is known to us, so the equation along one radius was solved finely by Runge and Kutta's method. Order 2.01 to 2.12 on QUAD4 and HEX8, 3.9 on QUAD9.
- **A flat wall, tilted ends, any e:** the answer is y. One length gives it to 1e-15. A growing one leaves 1e-5 or so on coarse cells, from the quadrature of the square root, and it falls faster than the cells' order.
- **The matrix** is PETSc's differences to 6e-8, and a test holds it there.

### S5: against the exact direction

Parts of the mesh over 5 and 10 degrees from the exact direction; nothing is over 20 but in the box. The floor is 0.1% of the furthest distance, 2% in the box.

| shape | Poisson | linear, e = 1% | eps = 0.01 | 0.05 | 0.2 | 1 |
|:--|:--|:--|:--|:--|:--|:--|
| made-up flare, 171,717 | 50%, 34% | 0.9%, 0.3% | 0.4%, 0.1% | **1.5%, 0.6%** | 3.8%, 1.6% | 8.6%, 3.6% |
| made-up double cone, 227,851 | 66%, 49% | 2.3%, 0.4% | 0.3%, 0.1% | **1.0%, 0.3%** | 9.5%, 0.9% | 21%, 8.6% |
| corner of 30 degrees, 74,305 | 47%, 25% | 3.1%, 0.8% | 1.5%, 0.3% | **5.6%, 1.9%** | 14%, 5.3% | 30%, 11% |
| three walls, 68,921 | 79%, 64% | w is lost | - | **17%, 7.0%** | 29%, 22% | - |
| circle, ellipse, sphere | 0; 41%, 21%; 0 | 0 | 0 | 0 | 0 | 0 |

![The flare's corner](figures/growing-corner.png)

![The flare's nose](figures/growing-nose.png)

![The whole flare](figures/growing-whole.png)

The most a direction turns along one cell's edge at the corner, flare level 1, by height as a part of the furthest; the exact one turns by 30:

| height | linear, e = 1% | eps = 0.01 | 0.05 | 0.2 | 1 |
|:--|--:|--:|--:|--:|--:|
| 1% to 10% | 11 | 14 | 14 | 14 | 12 |
| 10% to 30% | 4.2 | 12 | 7.7 | 3.9 | 2.1 |
| 30% to 60% | 3.0 | 7.5 | 3.0 | 1.5 | 0.8 |
| over 60% | 2.9 | 4.4 | 1.7 | 0.9 | 0.5 |

- **Round the nose,** in the cells of its picture, the largest angle is 6.8 degrees at eps = 0.05 and 9.0 at 0.2, for the linear form's 17.6 and Poisson's 96.
- **The two needs are now apart.** The floor sets the nose, and eps sets how wide the corner's fan opens. A larger eps is smoother and further from the exact direction.
- **Low at the corner it smooths less than the linear form:** 14 degrees along an edge against 11, below 10% of the height. e is small there. A fan starts at a point, so close to the corner it is narrower than a cell.
- **The cone's blunt tip** is still 31 degrees off in the lowest layers at its worst, for the linear form's 36. The tip there is given one node on the axis, and no e mends that [inferred].
- **The distance** is 0.96 to 1.14 of the exact one on the flare at eps = 0.05, and 0.98 to 1.00 above a tenth of the height. At the cone's tip it is up to 3.4 times too long, for the linear form's 8.7.
- **How small a floor:** 0.01% of the furthest still converged on the flare, and gave the distance to 2%. Nothing is lost as w was in S6. 0.3% is worse at the nose (1.38 times the distance) and gains one degree at the corner.

### S7: time and memory, alone on the machine

| nodes | linear form | nonlinear, eps = 0.05 |
|:--|:--|:--|
| flare, 684,873, QUAD4 | 2.7 to 2.9 s, direct | 14 s, 1.9 GB, direct; 11 s, 1.4 GB, multigrid |
| sphere, 2,097,152, HEX8 | 55 s, 5.0 GB, multigrid | 64 s, 7.1 GB, multigrid, 3 steps |

GMRES needs 3 to 8 iterations a step from eps = 0.01 to 1. An incomplete factorisation alone (`-nonlinear_pc_type ilu -nonlinear_ksp_gmres_restart 200`) takes half the time on the sphere, 34 s and 4.8 GB, but its iterations grow with e, from 11 to 94 on the flare.

### What it says for E5 and E6

The nonlinear form with a floor of 0.1% and eps between 0.05 and 0.2 is the one to beat. Which eps is a matter of how the grid lines are to look at the corner, which only the generator's product can say, so E6 should try both. The p form, E5, uses the same solve.

A5 holds: 75 files here and 56 outside are the same, since `src/field.C` lost its side integrals and multigrid settings to two shared headers. All tests pass, 89 in C++ and 25 in Python.

## E5: the p form

**What it is for.** The other way to a smooth direction that we know from other codes: Poisson's equation with |grad phi|^(p-2) in front of the gradient. The larger p, the nearer its distance to the exact one. It uses E4's solve, with p = 2, 4 and 8.

**In short.** It converges at every p on every shape, in 7 to 16 steps. At p = 8 it is far better than Poisson's direction and worse than E4's: over 5 degrees off on 10% of the flare, for 1.5%. It is wrong along the outer side, where it can not be given a slope. Its distance is the best of all the arms where the wall is sharpest, at the cone's tip.

```sh
bin/dev experiments/b4-wall-distance/compare_poisson.sh out/baseline out/power power > experiments/eikonal/data/compare-power.txt           # a minute and a half
bin/dev build/experiments/compare_poisson sphere 127 power 4,8 --multigrid > experiments/eikonal/data/compare-power-large.txt                # alone, 7 minutes
```

- **How it is solved:** each p from the last one's field, scaled by the one factor that gives the new equation's energy its least. |grad phi|^2 has a hundredth of its largest gradient, squared, added to it, so that the equation does not vanish where the gradient does.
- **S4 is met.** From the exact distance as the guess, p = 2 finds `solve_poisson`'s field to 1e-14. At p = 4 and 8 the error falls with every refinement towards the integral, at order 1.5 to 1.6 on QUAD4, 1.7 to 1.9 on QUAD9 and 1.8 to 1.9 on HEX8 between the two finest meshes. That is better than the p/(p-1) the plan
  expected. QUAD9 gains little over QUAD4, since the field is not smooth at the outer side. [measured]

| shape: parts over 5, 10 and 20 degrees | p = 2, Poisson's | p = 4 | p = 8 |
|:--|:--|:--|:--|
| made-up flare, 171,717 | 50%, 34%, 20% | 27%, 12%, 3.4% | 9.8%, 2.5%, 0.0% |
| made-up double cone, 227,851 | 66%, 49%, 28% | 42%, 25%, 9.3% | 24%, 11%, 2.4% |
| corner of 30 degrees, 74,305 | 47%, 25%, 5.2% | 28%, 12%, 0.6% | 16%, 5.6%, 0.0% |
| three walls, 68,921 | 79%, 64%, 41% | 63%, 42%, 19% | 43%, 21%, 0.0% |

- **The outer side:** up to 46 degrees off on the flare and 48 on the cone at p = 8, in a thin layer that p narrows and does not remove.
- **The distance** at p = 8: 0.96 to 1.10 of the exact one on the flare, and 0.96 to 1.14 on the cone, where E4's is up to 3.4 times too long at the tip.
- **The cost:** two million nodes take 194 s for p = 4 and 166 s more for p = 8, after Poisson's 26 s; 6.9 GB.

**A crash found and mended, in E4's code too.** hypre can not take down a multigrid whose factorisation smoother was chosen and never set up. That happened when the first guess was already the answer, and when the command line asked for another preconditioner, as E4's report suggests with `-nonlinear_pc_type ilu`. The solve now
returns such a guess as it is, and leaves the choice alone when the command line makes it. A test holds the first. The commit of E4 has the fault; none of its numbers were touched by it, since those runs ended normally.

## E6: every arm side by side

**What it is for.** To choose the direction that the generator gives. Nothing new is solved here: the numbers are those of E3, E4 and E5, each from its own data file, and the pictures are drawn from one run with every arm in it (`compare_poisson.sh ... power`, then `pictures.py`, as in E5).

**In short.** The nonlinear form of E4 is the best of the smooth directions wherever it can be told apart, and the only one that is right at the nose, at the outer side and at the corner together. **Recommended: that form, with a floor of 0.1% of the furthest distance and eps left as a setting, 0.1 unless told otherwise.** The exact
distance stays what the generator measures with.

![The flare's corner, every arm](figures/all-corner.png)

![The flare's nose, every arm](figures/all-nose.png)

![The whole flare, every arm](figures/all-whole.png)

### S5

| | exact | Poisson | linear, e = 1% | nonlinear, eps = 0.05 | 0.1 | 0.2 | p form, p = 8 |
|:--|:--|:--|:--|:--|:--|:--|:--|
| **Flare, 171,717 nodes:** over 5 degrees off | 0 | 50% | 0.9% | 1.5% | 2.5% | 3.8% | 9.8% |
| over 10 degrees off | 0 | 34% | 0.3% | 0.6% | 1.0% | 1.6% | 2.5% |
| largest angle round the nose | 0 | 96 | 18 | 6.8 | not drawn | 9.0 | 41 |
| largest angle over 60% of the height | 0 | 84 | 15 | 15 | 15 | 15 | 19 |
| turn along an edge, 1% to 10% of the height | 30 | 99 | 11 | 14 | 14 | 14 | 11 |
| 10% to 30% | 30 | 3.1 | 4.2 | 7.7 | 5.5 | 3.9 | 8.3 |
| 30% to 60% | 30 | 19 | 3.0 | 3.0 | 2.1 | 1.5 | 4.9 |
| over 60% | 30 | 50 | 2.9 | 1.7 | 1.2 | 0.9 | 3.6 |
| distance over the exact one | 1 | 0.78 to 1.73 | 0.76 to 2.03 | 0.96 to 1.14 | 0.96 to 1.14 | 0.95 to 1.14 | 0.96 to 1.10 |
| **Double cone, 227,851:** over 5 degrees off | 0 | 66% | 2.3% | 1.0% | 4.7% | 9.5% | 24% |
| largest angle in the lowest layers, at the tip | 0 | 37 | 36 | 31 | 31 | 31 | 18 |
| **Corner, 74,305:** over 5 degrees off | 0 | 47% | 3.1% | 5.6% | 9.0% | 14% | 16% |
| **Three walls, 68,921:** over 5 degrees off | 0 | 79% | w is lost; 28% at e = 5% | 17% | not run | 29% | 43% |

15 degrees is half the corner's turn, on its bisector: every smooth direction has it, and a smaller number there would be a fault.

### S6: how small a smoothing

The linear form loses w where a cell spans over about 2.2 e, so its outer cells hold its e up. The nonlinear form lost nothing at any floor down to 0.01% of the furthest and any eps down to 0.01. The p form has no length: p = 8 is as sharp as it was asked to be.

### S7: time and memory, alone on the machine but where said

| nodes | exact search | Poisson | linear | nonlinear, eps = 0.05 | p form to p = 8 |
|:--|:--|:--|:--|:--|:--|
| flare, 684,873, QUAD4 | 0.36 s | 3.7 s | 2.7 to 2.9 s, others running | 11 s, multigrid; 14 s, direct | 65 s after Poisson's, multigrid |
| sphere, 2,097,152, HEX8 | 8 s | 25 s | 55 s, 5.0 GB | 64 s, 7.1 GB | 360 s after Poisson's, 6.9 GB |

### Why this one

- **Against the exact direction:** that one turns by 30 degrees between two nodes, at every height over the corner. This is the sprint's reason. It is still the right one where nothing has to be smooth, and it costs a sixth or less.
- **Against the linear form:** the nose, 7 degrees for 18; a distance that can be used; and no e that the outer cells hold up. The linear form is sharper on the flare as a whole and smoother in the lowest tenth of the corner. In 3D they cost about the same.
- **Against the p form:** the outer side, the share of the mesh that is off, and the time. The p form is better only at the cone's tip.
- **Which eps:** it is how wide the corner's fan opens. 0.05 stays nearest the exact direction, 0.2 turns the least from cell to cell, and 0.1 lies between them in every row where it was measured. No measure here says which makes the better grid; that needs the generator to use it.

**What none of them does:** smooth the lowest layers. The wall itself turns there, and the turn from the corner's node to the next is 15 degrees for every arm.

## E7: the choice, and part E closed

**The choice** (decision 14, 2026-12-30): the generator's smooth direction is to be the nonlinear form of E4, with eps as a setting and 0.1 as its default. The p form stays in `src/` with its test, as a comparison, and is not offered. The exact distance stays what is measured with. Making the direction a product is work after this sprint.

**Is the p form the better one where the wall matters most?** E5 had it ahead in one place, the lowest layers at the double cone's blunt tip. That was against a floor of 0.1%. With smaller floors, eps = 0.1, in the lowest 0.1% of the height: [measured, `data/compare-floor.txt`]

| | floor 0.1% | 0.03% | 0.01% | 0.003% | p = 8 |
|:--|--:|--:|--:|--:|--:|
| cone, largest angle | 31 | 25 | 18 | 23 | 18 |
| cone, distance over the exact one | 0.94 to 3.43 | 0.93 to 2.20 | 0.96 to 1.54 | 0.94 to 1.16 | 0.97 to 1.13 |
| flare, largest angle | 4.1 | - | 1.6 | - | 4.2 |
| flare, distance over the exact one | 0.96 to 1.14 | - | 1.00 to 1.02 | - | 1.00 to 1.03 |

So the floor was the cause, and most of the lead goes: at 0.01% the angle is level at the cone's tip and better on the flare. The p form keeps the better distance at the tip. The price of a small floor is a sharper turn a little higher at the tip, 21 degrees along an edge for 15, between 0.1% and 1% of the height. The rest of the mesh does not change. **The floor
should be a setting too.** 0.1% is what the tables of E6 were made with.

**A correction: the p form can be given a slope outside** [derived, not run]. E5 and the plan say that its formula needs no flux there. It does not. For any length L over the furthest distance, phi = (p-1)/p (L^(p/(p-1)) - (L-d)^(p/(p-1))) solves the equation wherever lap(d) = 0, and the formula gives back d from it. So the flux to ask for on
an outer side is (L-d) n . (exact direction), with d and the direction from the exact search. That should take away the bad layer at the outer side. What it does elsewhere is not known.

```sh
bin/dev build/experiments/compare_poisson out/baseline/cone-block/cone.L1.exo 1 growing 0.001:0.1,0.0003:0.1,0.0001:0.1,0.00003:0.1 power 2,4,8
bin/dev build/experiments/compare_poisson out/baseline/flare/flare.L1.exo 1 growing 0.0001:0.1 power 8
```

## K: the solve on several ranks

**What it is for.** Ranks are copies of one program that share a job by messages. So far a field was solved by one. Several can be faster, and each needs less memory for its part of the matrix. This is a first step: every rank still holds the whole mesh and gets the whole field.

**In short.** The field on 2 and on 4 ranks is that of one, and two million nodes take 12 s on 8 ranks for 41 s on one. Multigrid's iterations do not grow with the ranks. The solver's memory is shared out and does not grow either, but the mesh's copies do: from 4 ranks on they are the larger part.

### What is in the code

- **`solve_laplace`, and `solve_field`, `solve_poisson` and `solve_smoothed` through it,** run on as many ranks as the mesh's communicator has. Every rank calls with the whole mesh and the same arguments, and gets the whole field, the same to the bit. The assembly was shared out already; new is the gathering of the field (`src/ranks.h`).
- **The direct solver is refused on more than one rank:** "the direct solver works on one rank only: on several, ask for Solver::multigrid". So is a mesh that is not whole on every rank.
- **`solve_nonlinear` does the same,** and with it the smoothed eikonal and the p form. What it summed over one rank's cells is now summed over all.
- **`coming_in`** counted one rank's sides only; it now looks at the whole mesh.
- **`bin/dev` gives the container 1 GB of shared memory,** for Docker's 64 MB. MPI's ranks talk through it: 8 of them take 41 MB, in proportion to their number, so 12 would have filled it.

```sh
bin/dev ctest --test-dir build -R "on 2 ranks|on 4 ranks"                   # K1, K2, and S3 on 2 ranks: 13 s
bin/dev experiments/eikonal/ranks.sh                                        # K3: one round of data/ranks.txt, 3 minutes, alone on the machine
```

### K1: the same field [measured]

The test solves on all ranks, and on each rank alone by the direct solver and by multigrid. The largest difference, over the mesh's own error; the bar is 1e-3. Poisson's field and the one between two sides, even layers and a first cell of 1e-5, and the smoothed distance with a slope outside:

| | 2 ranks | 4 ranks |
|:--|--:|--:|
| QUAD4 | at most 1.9e-5 | 2.3e-5 |
| QUAD9 | 3.6e-7 | 1.4e-6 |
| HEX8 | 5.9e-8 | 4.9e-8 |

**P1 is met on 2 ranks,** by B4's own test: order 1.99 to 2.02 in the root mean square on QUAD4 and HEX8 but for 1.98 on the coarsest HEX8 pair, 3.94 to 3.99 on QUAD9. On one rank A5 holds: 75 files here and 56 outside are the same.

### The nonlinear form [measured]

- **S3 is met on 2 ranks,** the test that decision 10 moved here. On 2 and 4 ranks the field is that of one rank's direct solve to 1e-13, in the same number of steps, also at a reach of 0.02 + 0.02 d, where multigrid smooths by an incomplete factorisation. So hypre's Euclid works on ranks, on these small meshes; no large one was tried.
- **A limit found on the way, and not of the ranks:** the p form at p = 4 on QUAD9 by multigrid stops at the seventh step, whose linear solve needs more than the 200 iterations of GMRES it is given. It does so on one rank too. With `-nonlinear_ksp_gmres_restart 200 -nonlinear_ksp_max_it 1000` it converges. E5 used the direct
  solver in the plane and did not see it. The p form is not offered, so nothing was changed.

### K3: time and memory [measured, `data/ranks.txt`]

Poisson's field, HEX8, a first cell of 1e-5. The first of two rounds; the second is within 5%, but for 2 ranks at the larger size, 24.4 s for 26.4. Memory is summed over the ranks.

| nodes | ranks | iterations | time | of it setting up, iterating, the rest | times faster | mesh and program | the solve | in all, a rank |
|--:|--:|--:|--:|:--|--:|--:|--:|--:|
| 912,673 | 1 | 42 | 16.0 s | 1.7, 10.7, 3.6 | 1 | 0.39 GB | 1.68 GB | 2.1 GB |
| | 2 | 42 | 9.5 s | 1.2, 5.5, 2.8 | 1.7 | 1.02 GB | 1.57 GB | 1.3 GB |
| | 4 | 41 | 6.1 s | 0.8, 3.1, 2.3 | 2.6 | 1.94 GB | 1.58 GB | 0.9 GB |
| | 8 | 40 | 4.8 s | 0.6, 2.3, 1.9 | 3.3 | 3.77 GB | 1.57 GB | 0.7 GB |
| 2,048,383 | 1 | 49 | 40.8 s | 4.1, 28.4, 8.3 | 1 | 0.82 GB | 3.79 GB | 4.6 GB |
| | 2 | 48 | 26.4 s | 3.7, 16.7, 5.9 | 1.5 | 2.13 GB | 3.53 GB | 2.8 GB |
| | 4 | 49 | 14.8 s | 1.8, 8.2, 4.8 | 2.7 | 4.04 GB | 3.52 GB | 1.9 GB |
| | 8 | 47 | 12.3 s | 2.0, 6.0, 4.3 | 3.3 | 7.83 GB | 3.51 GB | 1.4 GB |

- **The iterations stay level.** The plan feared that cutting the mesh across thin columns would weaken multigrid. It does not show here.
- **Four ranks are worth it, eight hardly.** From 4 to 8 the time falls by a fifth.
- **What holds it back:** the iterations are 4.8 times faster on 8 ranks, not 8; and "the rest" only halves, 8.3 s to 4.3. The rest is assembly, which is shared out, and what every rank does for the whole mesh: looking at each cell, numbering, taking the field in [which of these costs most is inferred from the code, not measured].
  The machine has 8 fast cores and 4 slow ones that share one memory, and a backup program took 1.2 to 2.6 cores meanwhile. So the times on 8 ranks may be on the high side [inferred].
- **The solver's memory does not grow with the ranks, the mesh's does,** by about 1 GB a rank at two million nodes. For a mesh that one machine can not hold as many times as it has ranks, the mesh would have to be split. That is out of this sprint's scope.
- The ranks' libraries are counted once for each, about 0.05 GB a rank.

### The bars

| bar | result |
|:--|:--|
| K1, the same field on 2 and 4 ranks, P1 on 2, A5 on one | met |
| K2, the direct solver refused, in words that name multigrid | met, and tested |
| K3, a finding | above |
| S3 on 2 ranks | met |

All tests pass: 97 in C++, six of them on ranks, and 25 in Python. **With this the sprint's five points are met.**
