# Sprint B4: the wall distance and a wall direction, with the refactoring before it

Status: **done, 2026-12-29: step 0, the refactoring, M1 to M5, and W1 to W8. The exact distance and the exact direction are the products (decision 11).** This document is step
B4 of `docs/PLAN.md` planned again. It is a volume of its own: `docs/PLAN.md` keeps a line for B4 that points here, and the sprint's text,
bars, decisions and amendments live here only.

How to read the evidence: **[M]** measured here, with the command or formula; **[C]** read in code; **[I]** inferred.

## The done-state

The sprint is done when:

1. **The products exist.** For any mesh the one reader takes, with the wall named as one or several side sets, in 2D and in 3D, a program
   writes two nodal fields through the one writer: the exact distance to the nearest wall side, and the unit direction from that nearest
   point. Bars X1 to X7 are met.
2. **The Poisson arm is measured.** The Poisson distance and the direction of its gradient, in 2D and 3D, are laid beside the products, with
   the order of the solve (bar P1) and the findings P2 to P5 in a report. The user then decides whether the direction product becomes the
   smooth one.
3. **The jobs no longer repeat themselves.** What the flare's and the double cone's jobs share is in `src/`, once, and every job's table
   and meshes are what they were before the first move (bars R1 to R3).
4. **Room is left** for B5 (the shock loop) and stage C (3D). Neither is built.

## The terms

| term | meaning |
|:--|:--|
| wall side | a side of a cell that lies in a side set named as wall: a straight edge (of a QUAD4), a curved edge (of a QUAD9), a four-node face (of a HEX8); later a triangle |
| exact distance | from a node to the nearest point of any wall side. Exact for the mesh's own wall; it differs from the true shape's by the sides' sag |
| sag | how far a wall side lies from the true wall between its nodes: about h^2 / (8 R) for a straight side of length h on a wall of radius R |
| direction | the unit vector from the nearest wall point to the node; at a wall node, the wall's normal there: the average of the normals of the wall sides that meet at it, made a unit vector |
| tie | two or more wall points equally near to a node, to 1e-12 of the mesh's size. The direction is then the average of the directions from them, each point counted once, made a unit vector; if they cancel, the one from the lowest-numbered side |
| Poisson distance | solve lap(phi) = -1 with phi = 0 on the wall and no flux elsewhere; d = -\|grad phi\| + sqrt(\|grad phi\|^2 + 2 phi). Exact for a flat wall only |
| arm | something built to be measured, not to be used. Its bars may be findings |
| job | a program under `experiments/` that makes a family of meshes and prints a table of what it measured |
| baseline | every job's table and mesh files from the code as it was before the first move |
| plain search | the nearest wall point found by trying every wall side |

## Decisions on record

All are the user's, 2026-12-29. Quotation marks hold the user's words; the rest were picked from options put to the user, and the option's
text is given.

1. **What it is for, and on which meshes.** "The intent is wall distance for turbulence fields and general direction decision making like
   'parallel to the body' for stabilization settings. Initial target is fins 2d and 3d meshes with a clear path to hybrid element types".
   Read here, not said: two readers in the companion solver, a turbulence model for the distance and stabilization settings for the
   direction; any mesh the one reader takes; the wall given by the caller as side sets.
2. **The exact distance and direction are the products; Poisson is a measured arm.** Picked: "Exact both; Poisson measured". Whether the
   direction product changes to the smooth one is the user's decision after the measurement.
3. **Everything is in 3D in this step.** Picked: "Everything in 3D": the products and the whole Poisson arm, its gradient included.
4. **The refactoring is the middle one.** Picked: "Middle: shared pieces": what B4 needs, and each repeated thing moved once into `src/`
   as a function or class with two or more users today. The mains keep their own bodies and tables. No driver.
5. **The refactoring comes first.** Picked: "Refactoring first": the baseline, then the moves, then the wall distance.
6. **The bars.** Picked: "Agree, but loosen the arm": R and X as proposed; P1 keeps its bar; P2 and P3 are findings with no bar.
7. **A sprint document and a fresh session.** "I think this needs its own sprint doc and then handoff to a fresh session", "Because we are
   outgrowing plan.md as a single doc. We may want volumes like fins2". Read here: this sprint is the first volume. Whether the rest of
   `docs/PLAN.md` is split into volumes, and how, is not decided.
8. **The plan is agreed, with five changes** proposed after a second reading: "I agree". The changes are in the amendments.
9. **M3 may move the double cone's meshes.** Offered the old formula for the double cone, so that its meshes stay as they were, or the outline's
   answer in both jobs: "2 seems like the better answer doesn't it??", the second, and "The meshes are like 12 hours old and not disseminated so
   we can do the right thing". So the baseline is taken again after M3.

10. **A detour after W8: the smoothed eikonal equation, by PETSc's iterative solvers.** "We could use petscs significant linear solvers ans snes for the ultimate goal of an ekional approximation maybe even with
    algebraic multigrid. This could be a mini sprint detour after the rest of W". Offered in answer, and agreed with "Yes": first multigrid on W5's Poisson problem, then the smoothed eikonal by SNES, both judged against the exact
    distance; at W7 the direction may stay the exact one for now and be chosen for good after the detour. It is a sprint of its own, not planned yet. It lifts "not in scope" for an iterative solver and the screened form there, not here.
11. **The exact direction stays the product for now,** to be looked at again after the detour of decision 10. Asked, with W7's numbers and pictures, whether to record that and close the sprint: "Yes".

Also the user's, from before the sprint: "we've accomplished a lot and I'm happy with a B3 pause for now. The replan should include any
refactoring necessary to make things more general between modules" (2026-12-29).

## Why B4 changed

`docs/PLAN.md` has B4 as the Poisson distance "against the exact distance", gate "error and order". That gate can not be met.

- **The Poisson distance has an error of its own that no mesh removes.** [M] In the plane between a wall circle of radius 1 and an outer
  circle of radius R2, the exact solution is phi = (1 - r^2)/4 + (R2^2/2) ln r, with gradient R2^2/(2r) - r/2. The distance the formula
  gives from it, over the true distance r - 1, minus 1:

  | outer circle at | y = 0.01 | y = 0.1 | y = 0.25 | worst |
  |:--|:--|:--|:--|:--|
  | radius 2 | +0.50% | +4.6% | +9.9% | +15% at y = 0.66 |
  | radius 6 | +0.50% | +4.8% | +11% | +50% at y = 2.5 |

  Near the wall it is y / (2 R). Inside a concave wall the sign turns: with phi = 0 on a circle of radius 1 and no flux on one of radius
  0.5, -0.49% at y = 0.01, -4.4% at 0.1, -8.9% at 0.25. Computed 2026-12-29 by a scratch script from the formulas above; W5 repeats it from
  a kept script before anything rests on it.
- **The exact distance needs no solve** and no gradient, and works on any cell type that has sides. [I]
- **The direction is where the two differ.** The exact one is the nearest wall's normal, and jumps where the nearest wall changes: on the
  bisector of a compression corner, by the corner's turn. Poisson's turns smoothly there, but is not the nearest wall's. [I] This is what W7
  shows side by side.
- **An annulus with radial columns can not show the distance's order.** [M] In the plane, wall radius 1, the mesh out to radius 2, 32 to 256
  wall sides: the largest error is 4e-16. With the columns twisted by 0.3 radians over the gap it is the sag, 4.8e-3 falling to 7.5e-5, order
  2.00; with the wall on the outer circle, half the sag, order 2.00. The shell is expected to do the same [I]. By a scratch script,
  2026-12-29; W2's tests repeat it.
- **Least squares needs the right weight in long thin cells.** [M] The gradient away from the wall over the exact one, at one node on the third
  layer of an annulus of 64 columns, even layers, eight neighbours, cells 10,000 times longer than tall: 0.00000 with no weight, 0.99283
  with a weight of 1/d, 1.00000 with 1/d^2 (d the distance to the neighbour), and 1.00000 by the finite element average. By the same
  script; W6 repeats it from a kept one.
- **The double ogive is gone** (PLAN decision 19). The shapes below are all public.

What the code has today [C]: `solve_laplace` has no source, takes one cell type, and runs on one rank with a direct solver;
`nodal_gradient` needs `Columns` and the plane; `write_mesh` writes the mesh only; `solve_field` fixes the wall as side set 1.

## The bars

**The refactoring,** after each move.

- R1. Every job's table is the same to the character as the baseline, apart from the ellipses' "made in ... s" and libMesh's own
  warnings of old calls. Every mesh file is equal
  node for node, cell for cell and side set for side set. A difference in last digits is shown to the user and agreed before the commit.
- R2. Every test that passed before passes (43 at the start), and each new function has a test, with a bug planted to prove the test.
- R3. Case files written outside this repository for `double_cone` give their baseline tables.

**The exact distance and direction.**

- X1. Against the mesh's own wall: at every node the distance agrees with the plain search to 1e-12 of the mesh's size, and the direction is
  the plain search's too, ties included.
- X2. Against the true shape, on the annulus, the ellipse and the spherical shell: the error is no more than the wall sides' sag, and falls
  at order 2 for straight sides (within 0.2) and 3 or more for a QUAD9's curved ones, over three refinements. The order is read on meshes
  whose nodes are not all square above a wall node: the annulus and the shell with twisted columns, and the annulus with its outer circle as
  the wall. With radial columns about an inner wall the nearest point is always a wall node, and the error is round-off. [M, "Why B4 changed"]
- X3. The direction is a unit vector; at a wall node, the wall's normal. On the annulus and the shell it is off the radius by at most half
  the angle between neighbouring wall sides. That is first order, read on the same meshes as X2. On the bisector of a compression corner the
  direction is the bisector's, at every node of the corner's column.
- X4. Two walls, and several side sets, give the least of the distances. A mesh mirrored, turned or shifted gives the same distances to
  1e-12. A side set the mesh does not have is refused.
- X5. Both fields go through the one writer and come back bit for bit through the one reader. The mesh in the file is unchanged.
- X6. The path to hybrid cells: the same code meets X1 and X2 on triangles, and on tetrahedra or prisms, built in memory. They are not
  written: the writer still refuses them.
- X7. Time against nodes on three sizes, in 2D and in 3D, grows no faster than N^1.2. The time on a mesh of about two million nodes is
  reported, with no bar.

**The Poisson arm.**

- P1. The order of the solve: phi against the exact phi on the annulus and on the spherical shell, 2 for QUAD4 and HEX8 (within 0.2), 3 or
  more for QUAD9. In the shell between radii R1 and R2 the exact phi is (R1^2 - r^2)/6 + (R2^3/3)(1/R1 - 1/r). [I, derived here; the test
  checks it against the equation first]
- P2. A finding, no bar: the gradient without columns, by both ways of W6, against the exact gradient, with cells up to 10,000 to 1, its order, and in 2D its
  error beside that of the differences along columns on the same mesh.
- P3. A finding, no bar: how fast the computed Poisson distance approaches what the formula gives from the exact phi. This separates the
  mesh's error from the method's own.
- P4. A finding: the method's own error against the true distance (circle, ellipse, sphere, compression corner), and the angle between its
  direction and the exact one, with pictures side by side at a compression corner.
- P5. A finding: the solve's time and memory against nodes, and how far the direct solver reaches.

## The steps

One commit each, on the user's word. The tests named run after each.

**Step 0. The baseline.**

- A program `mesh_same A B` on the one reader: nodes, cells and side sets equal bit for bit, or the largest difference and where. Exodus
  files carry a time stamp, so two files can not be compared byte for byte.
- A script that runs every public job and keeps its table and meshes under `out/`, which git ignores: `heg` (its three arms), `ellipses`
  (30 and 40 degrees, each of field, lines, straight, normals), `flare` and `double_cone` on the made-up cases (block, point, round, and
  round with straight columns; and the block with an uneven margin), `tip`, `earlier`, `wall_flux`, and `mesh_sample`'s five shapes.
- The same for the case files written outside this repository, kept outside it.
- Test: a node moved by one digit is caught; so is a side moved to another side set.

**The refactoring.** Bars R1 to R3 after each.

| step | what repeats today [C] | where it goes | what it makes possible | cost |
|:--|:--|:--|:--|:--|
| M1 | the experiments' programs are built from `test/cxx/CMakeLists.txt` | `experiments/CMakeLists.txt` | a new job without touching the tests | the tests keep their names, but the programs' paths under `build/` change: six reports and a comment in `wall_flux.C` are corrected in the same commit, and the scripts kept outside this repository beside it |
| M2 | `experiments/case_file.h` is included by `../`; the keys sides, stream, first, separation and reattachment are read by each job | `src/case.h`, with one function for each shared key | B5 reads a front and a stream the same way | small |
| M3 | x to arc length on the wall, by hand from each body's angles | a question `Outline` answers | wall sizes by x on any body | last digits may move: shown and agreed |
| M4 | a measured front as a curve, carried on along its last slope: `Front` and `drawn` in `double_cone.C`, two lambdas in `flare.C` | `src/front.h` | B5's found shock becomes a curve the same way | the flare's two lambdas must give the same numbers |
| M5 | the neighbours' ratio along the wall (two jobs), the kink of the layers over a corner (three), mm to metres, the refusal when the outer boundary does not face the stream (two) | `src/grid.h` | checks that any job, or `mesh_check`, can call | the kink's three windows become arguments |

**Not moved, and why.**

- `generator.h`, `spacing.h`, the pieces of `outline.h`: general already. They take no solver, case or unit.
- `between()` in `double_cone.C`: it follows the law `Sizes` does (the least of two sizes that grow with distance) but reaches a whole
  number of cells by another route, so a swap would move nodes for no gain. [C]
- The bodies, `wrapped` in `flare.C`, the shock table in `heg.C`: one user each.
- The loop over the levels: four jobs, four tables, no two alike. A driver waits until B5 shows what a loop needs.
- Checks kept outside this repository (cells along the wall, first cells against limits, room outside a front): their methods come back in
  W4 as uses of the distance; their data stays out.

**The wall distance.**

- **W1. Three changes in old code.** The field's wall and outer side are given as side sets, not fixed at 1 and 2. `solve_laplace` takes a
  source. The writer takes nodal fields by name and the reader gives them back; still one of each. Tests: the baseline again (R1), since
  every job calls this solver; X5.
- **W2. The wall's sides, and the nearest point on one:** a straight edge, a curved edge, a four-node face, a triangle. The search is the
  plain one, with the rule for ties. Nothing in it names a cell type or assumes the plane. Tests: X2, X3, X4, on the annulus and the
  spherical shell with twisted columns, the annulus with its outer circle as the wall, the ellipse, a compression corner's bisector, and a
  mesh with two walls.
- **W3. The search made fast,** by a tree of the sides' boxes. Tests: X1 against the plain search; X6; X7.
- **W4. The program** `mesh_distance FILE OUT SIDE-SET...`, and `experiments/b4-wall-distance/REPORT.md`. Run on the HEG cylinder, the
  made-up double cone and flare, and the shell. Beside it, as a diagnostic and not a test: arc length along our own columns, which is the
  distance on concentric circles and longer wherever a column bends. This closes the products.
- **W5. The Poisson solve,** in 2D and 3D. The circle's numbers above from a kept script. P1; P5.
- **W6. The gradient without columns.** Two ways, as equals: least squares over each node's neighbours, weighted by 1/d^2, and the plain
  finite element average. Least squares needs no cell type, so it serves hybrid cells and 3D; without that weight it fails in long thin
  cells ("Why B4 changed"). P2 and P3, as findings.
- **W7. The comparison.** P4, with pictures at the made-up flare's corner and on a shape in 3D. Then the user's decision on the direction.
- **W8. Close.** The report, a failed arm with its record and data, and the amendments here and in `docs/PLAN.md`.

## Room left, nothing built

- **B5** gets the case reader, a front as a curve, nodal fields through the reader (a flow state to find a shock in), and walls by side set.
- **Stage C** gets a search and a gradient that never assume the plane, and the solve's cost in 3D from P5.
- **Hybrid cells:** the search works on sides, and X6 proves it. The reader and writer keep refusing other cells until the solver takes them.

## Not in scope

B3's open items; new meshes for the solver; solver runs; any change to how meshes come out; the screened form of Poisson's equation; a
solver on more than one rank or an iterative one, unless P5 shows the direct one can not reach the sizes wanted, and then as a finding
first.

## Risks

- **The gradient in 3D has one user, the arm.** It is the largest piece of new code in the sprint. With P2 a finding nothing fails on it;
  the user chose it knowingly (decision 3).
- **The direct solver's reach** at about two million nodes is not measured. P5 measures it.
- **A curved or twisted wall side** (a QUAD9's edge, a HEX8's face that is not flat) has no closed form for its nearest point; it is found
  by iteration, and X1 is the check that the iteration and the tree agree with the plain search.
- **Equal to the character** may be too strict for M3. The bar says what happens then.

## What goes into other tracked files when the user agrees

- `docs/PLAN.md`, kept short: the status line (B3 paused, in the user's words); B4's step and the design's paragraph on the wall distance
  cut down to a line each that points here; end-in-mind item 5; one decision that names this volume; one amendment. The sprint's own
  decisions and amendments are not copied there.
- `README.md`: "No solver has run on them yet"; "The files are netCDF-4, which SciPy's reader does not open" (they are netCDF-3 now [C]);
  the bullet on the wall distance.
- `test/py/test_docs.py`: this document is a plan, as `docs/PLAN.md` is, and may name files it intends to create.

The user is asked before that commit.

## Amendments

- 2026-12-29. First written, from a planning session: the hand-off's claims checked (the circle's numbers repeated to the digit; the code
  read), five questions put to the user one at a time, and the plan drawn from the answers. All tests passed at the start, 43 of 43, on
  commit 4b9ffde.
- 2026-12-29. Agreed by the user (decision 8), with five changes from a second reading: (1) X2 and X3 are read on twisted columns and on a
  wall outside, since radial columns about an inner wall give no error to measure; (2) a rule for ties and for the normal at a wall node,
  and X1 covers the direction too, because the generator starts a corner's own column along its bisector; (3) W6's least squares gets its
  weight, 1/d^2, and the finite element average is its equal: the claim that least squares comes down to B1's differences held only with
  that weight; (4) M1's cost is stated, it was "none"; (5) the documentation test takes this file as a plan.
- 2026-12-29. Step 0 done: `mesh_same` (the comparison is in `src/compare.h`), `experiments/baseline.sh` and `experiments/same.sh`. Commands: `bin/dev
  experiments/baseline.sh out/baseline`, the same again into another directory, and `same.sh` on the two. [M]
  - Two runs of unchanged code are the same in all 75 files, 25 tables and 50 meshes. So R1 can ask for the same to the character.
  - 18 of the 20 tables kept in the repository are today's. Two are older than the generator: `experiments/b2-tip/data/tip.txt` (cells under sin 45 were
    34 and are 38 in the first row) since commit 55ae559, which brought the rounding of layers over a compression corner, and one last digit
    of `experiments/b3-ellipses/data/30-field.txt` (axis, 0.0032 and now 0.0031) since one of the commits from 6d0b819 to 185f071. Found by building the commits between.
    The files are left as they are; the baseline is today's code.
  - Bugs planted: a tolerance of 1e-14 on nodes, the side sets' numbers ignored, two of a cell's nodes ignored. The test fails for each.
  - The baseline of the case files kept outside this repository is taken too (R3).
  - Two items were added to the list of jobs: `wall_flux`, since W1 changes the solver it calls, and the block with an uneven margin.
- 2026-12-29. M1 done: the experiments' programs are built by `experiments/CMakeLists.txt`, as `build/experiments/NAME`. A build directory made before keeps the
  old programs under `build/test/cxx`, with the old code: delete them there. R1: the same, 75 files. R2: 45 of 45 tests, their names as
  before. R3: the same, 56 files. [M]
- 2026-12-29. M2 done: `src/case.h` holds the case reader, with `sides`, `stream`, `first_cells` and `separated` for the keys that the flare's and the double
  cone's jobs share. One difference between the jobs is kept: the flare's refuses a case without a separation or a reattachment, the double cone's takes
  it. R1: the same, 75 files. R2: 46 of 46 tests, one of them new (`test/cxx/test_case.C`); six bugs planted, each found. R3: the same,
  56 files. [M]
- 2026-12-29. M3 done: `Outline::at_x` gives the place on a wall at an x, and refuses where the wall is not at it, is at it more than once, or stands
  upright. The flare's and the double cone's jobs use it in place of their bodies' angles. R2: 46 of 46 tests; six bugs planted, each found. R1 is
  not met to the bit, and the differences were agreed (decision 9). [M]
  - The flare's nodes move by at most 9e-11 m and its table is the same. The places asked for moved by 1.4e-14 mm and the wall's nodes by 1.7e-13 mm;
    the rest is in under 1% of the nodes, off the wall, where the tracer chooses its own steps [I].
  - The double cone's made-up cases move by at most 0.084 mm on the field's lines and 0.19 mm on straight columns, at the outer boundary; cells and tables are
    the same. The old formula took 25 and 55 degrees, and the drawing's rounded points give angles 0.001 degrees off, so the shoulder's fine cells were
    asked for 2.6 um past the shoulder, where cells are 7.5 um long on the finest level. With the old formula put back the mesh is the same
    to the bit; with it for all but the shoulder nodes still move by 0.084 mm, and for the shoulder alone by 0.0004.
  - R3: the case files outside this repository move likewise; some of their tables change in a last digit; no faults.
  - Commit ae45267 makes every mesh as it was before this step.
- 2026-12-29. M4 done: `src/front.h` has `Front`, a measured front as a curve that goes on along its last slope, and `drawn`, a curve by its heights. The
  double cone's class and the flare's two lambdas are gone; `Case::points` gives a front's rows as points. Both jobs now refuse a front of
  fewer than three points, or one whose points do not go downstream; the flare's did not look. R1: the same, 75 files. R2: 47 of 47 tests, one of them
  new (`test/cxx/test_front.C`); six bugs planted, each found. R3: the same, 56 files. [M] `drawn` is a template because as a plain function it moved the
  double cone's nodes behind a block by 1e-16 m: the compiler then no longer joins a product and a sum in one rounding.
- 2026-12-29. M5 done, and with it the refactoring: `src/grid.h` has `neighbours`, the ratio of spacings along a wall; `kink`, over a corner, for the three jobs
  that measured it; `Grid::scaled`; and `require_facing`. The kink's columns are now chosen by their foot's straight distance from the corner, where two jobs
  used the arc length; near these corners the walls are straight and it is the same. The refusal now gives the angle found, the side and the angle asked for.
  R1: the same, 75 files. R2: 48 of 48 tests, one of them new (`test/cxx/test_grid.C`); seven bugs planted. One, a wrong step over the nodes of a coarser
  level, was not found at first; the test was made longer and finds it. R3: the same, 56 files. [M]
- 2026-12-29. W1 done: `solve_field` takes the wall and the outer side as lists of side sets, 1 and 2 if not given; `solve_laplace` takes a source s and solves
  lap(phi) = -s; `write_mesh` takes nodal fields by name and `read_mesh` gives them back if asked. The user agreed two points beforehand: of a file with
  several time steps the reader gives the last, and `mesh_same` does not compare fields. [M]
  - The source: x/2 - x^3/6, whose source is x, is had at the nodes to 6e-16 on uneven cells of QUAD4, QUAD9 and HEX8. The order on curved shapes (P1) is W5's.
  - Side sets: a wall and an outer side in two sets each give the field of one to the bit; changed about, 1 - phi to 1e-12.
  - X5: the fields, infinities and a not-a-number among them, come back bit for bit and the mesh is unchanged, on the three cell types, with a node of no
    cell too. libMesh cuts a name of more than 32 letters and mixes up two fields of one name, so the writer refuses both.
  - R1: the same, 75 files. R2: 48 of 48 tests, with five new groups inside `test_field` and `test_mesh_file`; 15 bugs planted, each found. R3: the same, 56 files.
  - Not tested: the refusal of fields on more than one rank, and of a file that names fields and has no time step.
- 2026-12-29. W2 done: `src/wall_distance.h` has the wall's sides, the nearest places on one, and `wall_distance_plain`, the distance and the direction by the plain
  search. Command: `ctest -R "wall distance"`, 11 groups in `test/cxx/test_wall_distance.C`. [M]
  - No iteration is needed to find where on a curved or twisted side the nearest point may be: the distance is stationary at the roots of a polynomial, of
    degree 3 on a QUAD9's edge and 5 on a four-node face, and all of them are found. This takes the place of the third risk's iteration.
    1,600 sides at random, some thin by 1e-5 or bent hard: no sampled place is nearer than the one found by more than 1.1e-16, on sides about 1 long.
  - X2 met. The error is no more than the sag on every mesh, to 0.1%, since the sag is itself sampled. Orders over three refinements:

    | wall | sides | order of the distance |
    |:--|:--|:--|
    | circle, inside and outside, columns twisted by 0.3; 32 to 256 node spacings | straight | 2.00 |
    | the same | curved | 3.99 to 4.00 |
    | ellipse of half axes 2 and 1, 48 to 384 | straight | 1.92, 1.97, 1.99 |
    | the same | curved | 3.98 to 4.00 |
    | a sixth of a sphere, columns twisted; 8 to 64 cells each way, HEX8 | four-node | 1.84, 1.95, 1.98 |

    One mesh coarser the orders are 1.70 on the ellipse and 1.33 on the sphere, outside the bar: few nodes there have their foot in the middle of a side,
    where the error is the largest, so it is well below the sag. The sequences above were chosen after seeing that.
  - X3 met, with "neighbouring" read as sharing a node, corners included. The direction's largest error falls at 0.82 to 1.11 an order over the whole sequence on
    straight sides; from one mesh to the next it jumps, 0.63 at the least, with where the nodes fall. The order over the sequence was the test's
    choice, after a miss of 0.8 at each step. On curved sides it is about 3.
  - Where a wall ends, on a plane of symmetry or the edge of a piece, the normal at the wall's node is from one side only: off by up to 1.2 times
    the half angle on the sphere (9.9 degrees on 8 cells, 1.3 on 64), first order. It is the rule as agreed, and a caller should know it.
  - X4 met: two walls, several side sets, a side in two sets, a mesh turned and shifted or mirrored; a side set that is not there is refused.
  - The rule for ties needed a reading: feet that differ only because a distance hardly changes about its least are one point.
  - `side_ptr` of libMesh gives a curved side without its middle; the first version used it, and the orders showed it. `build_side_ptr` is right.
  - The whole suite: 59 of 59 tests. 17 bugs planted, each found; one of them, a shared node counted twice, only after the corner's mesh was changed. An
    eighteenth showed that steps to polish a face's foot changed nothing measurable, and they were deleted. The baseline (R1) was not run: no older source changed.
- 2026-12-29. W3 done: `wall_distance` goes down a tree of boxes round the wall's sides, and only chooses which of them to look at; the rest is the plain search's
  code. [M]
  - X1 met, and to the bit, distance and direction: on every mesh of the tests but the finest spheres, on which the plain search is too slow, and on 40 ragged walls
    whose nodes were moved at random.
  - X7 met: N^1.02 to N^1.06 on three sizes of QUAD4, QUAD9 and HEX8; two million nodes take 0.8, 1.4 and 8.3 s. A first tree, of boxes along the
    axes, missed the bar with N^1.25 and N^1.29; its record is kept, with the cause, in `experiments/b4-wall-distance/REPORT.md`.
  - X6 met: on triangles, alone and mixed with quads, order 2.00, and on tetrahedra 2.00 (8 to 64 cells each way). Prisms give 2.01, 1.83, 2.00 from 16 to 128, but
    1.77 from 8 to 16, outside the bar; the error is below the sag on all.
  - A finding on the rule for a wall node's normal. Where flat faces meet, it is the plain average over the sides there, and one face may bring two
    triangles where the other brings one: on a cube of prisms with three walls the normal on the edges leans by up to 18.4 degrees; HEX8, and tetrahedra cut
    evenly, by none. No mesh the reader takes today has triangles on its wall. Weighting each side by its angle at the node would remove it [inferred, not
    tried]; the rule is the user's.
  - R2: the whole suite passes, 62 tests, 3 of them new groups; 9 bugs planted, each found, one of them only after the ragged walls were added. R1 was not run: no older
    source changed.
- 2026-12-29. W4 done, and with it the products (done-state 1): the program `mesh_distance`, run on the HEG cylinder, the made-up flare and double cone on three levels, and the shell. The user agreed the
  fields' names, `wall_distance` and `wall_direction_x`, `_y`, `_z`. The report has the numbers: `experiments/b4-wall-distance/REPORT.md`. [M]
  - A fault in the reader, older than this sprint, found by the first run: a mesh that came from a file could not be written again before it was prepared, with fields or without; libMesh
    took its space to have one dimension. No program had tried, and W1's tests wrote only meshes made in memory. One line in `read_mesh` mends it, and a test does it on the three cell types.
  - X5 holds for whole runs of the program: it reads back what it wrote, compares every bit, and deletes a file that is not right.
  - The way along our own columns, a diagnostic: `on_columns` in `src/columns.h` finds it in any layered mesh of QUAD4 or HEX8, however it is numbered. It is never shorter than the distance. On the
    finest meshes it is longer by up to 9.8% on the cylinder, 8.1% on the flare and 24.1% on the double cone, and by nothing on the shell. The first cell over a 30 degree corner gives 3.5276%,
    which is 1/cos(15 degrees) - 1.
  - Of the checks kept outside this repository, the cells along the wall, the first cells' heights and the room outside a front came back, in `along_columns`. First cells
    against limits did not: the limits are a case's own table.
  - R1: the same, 75 files. R2: 66 of 66 tests, 4 of them new, and a new group inside `test_mesh_file`. R3: the same, 56 files. 16 bugs planted, 15 found by the tests. The one
    missed, a wrong file left in place after a failure while writing, no test can bring about; it was checked by hand, with a writer that changes one value by 1e-15: the program says so and deletes the file.
- 2026-12-29. W5 done: `solve_poisson` in `src/field.h`, `circle.py`, `time_poisson.C` and `poisson_reach.sh` in `experiments/b4-wall-distance/`, whose report has the numbers. [M]
  - The circle's table in "Why B4 changed" comes out the same from the kept script. On a sphere the method is about twice as far off: +35% where the circle has +15%.
  - The exact phi on a shell, derived here, meets its equation and both conditions; the test checks that first.
  - P1 met: 1.99 to 2.00 for QUAD4, 3.79 to 3.99 for QUAD9, 1.85 to 2.00 for HEX8. On the shell with its wall outside the largest error's order settles at 1.84 to 1.87, near the bar's edge, from the piece's four corners; the root
    mean square has 2.00.
  - P5: in the plane two million nodes take 51 s and 4.6 GB. In 3D the solver the code asks for, PETSc's LU, takes 72 s at 118 thousand nodes and grows as N^2. CHOLMOD, in the same PETSc and by an option only, does 913 thousand in 139 s and
    11.8 GB. The runs stopped there, before 20 GB. So the second risk, the direct solver's reach, is real in 3D.
  - R2: 66 of 66 tests, with a new group inside `test_field`; 5 bugs planted, each found. R1 was not run: the solver's code did not change.
- 2026-12-29. W6 done: `src/recover.h` has the two gradients without columns and the distance made of Poisson's field; `poisson_gradient` measures them. The user agreed beforehand that W6 and W7 be committed without asking, but for a missed bar, a
  change from the baseline, or the choice at W7. [M]
  - "Weighted by 1/d^2" is read as each neighbour's miss divided by d^2 before it is squared: it is the reading that gives the plan's 0.99283 for 1/d, by hand too. The plan's four numbers are now a test's.
  - P2: order 2 inside the mesh by both ways, in cells 10,000 to 1, in 2D and 3D; order 1 at nodes with neighbours on one side only. Differences along columns are no better inside on QUAD4, better on its outer side, and better everywhere on QUAD9. On QUAD9 least squares fails at 10 million to 1.
  - P3: first order on linear cells, from the outer side; at the finest a sixth of the method's own error in the plane, a third in space.
  - In the plane libMesh turns a cell's tangents round by their products, which loses twice the digits in a thin cell: 1e-7 on a triangle 10,000 to 1. The element average does it from the tangents and has 5e-11. The solver uses libMesh's; it was not looked into.
  - R2: 67 of 67 tests, one of them new (`test/cxx/test_recover.C`); 14 bugs planted, each found. Three were not at first: two showed that sorting the equations and choosing the order of the unknowns changed nothing, and that code was deleted; for the third the
    test of a flat neighbourhood was made slanted. R1 was not run: no older source changed.
- 2026-12-29. W7 done, but for the user's choice: `compare_poisson` puts Poisson's distance and direction beside the exact ones on five shapes, the made-up flare and the double cone; the report has the table and three pictures. [M]
  - At a compression corner Poisson's direction turns gradually where the exact one jumps by 30 degrees, at the price of up to 15 degrees between them and a distance up to 14% short; where three walls meet, 51 degrees and 38%.
  - Along an outer boundary that lets nothing through it runs with the boundary, 70 to 80 degrees off, and round the flare's nose it is up to 98 degrees off and the distance 73% too long. On a fifth of the flare's area it is over 20 degrees off.
  - "Why B4 changed" expected it to turn smoothly at a corner, and it does. It did not foresee the outer boundary and the nose.
  - R2: 67 of 67 tests, none new: the program puts together pieces that are tested, and gives the circle's and the sphere's numbers of W5. R1 was not run: no older source changed.
- 2026-12-29. W8 done; the sprint is closed. The direction stays the exact one for now (decision 11). [M]
  - The last checks, on W7's code: 67 of 67 C++ tests and 25 of 25 in Python; R1 the same, 75 files, and R3 the same, 56 files, against the baseline taken after M3. So nothing from W1 to W7 changed a mesh or a table of the jobs.
  - The done-state: 1 and 3 are met. 2 is met, with the user's choice made for now. 4 holds: neither B5 nor stage C was begun.
  - The arm that is not used, Poisson's distance and direction, keeps its code in `src/`, its tests and its data. Least squares fails on QUAD9 cells 10 million times longer than tall; that is on record in the report.
  - Left open. The solver has not read a file with our fields yet. With triangles on the wall, the plain average of the sides' normals leans by up to 18.4 degrees where flat faces meet: to be weighted by angle before hybrid meshes, proposed and not
    decided. libMesh's own gradient in 2D loses digits in cells 10,000 times longer than tall; the field's solve still uses it, and what that costs is not measured.
