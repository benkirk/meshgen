# Sprint: multigrid for the field, several ranks, and a direction that turns smoothly

Status: **agreed 2026-12-29 (decision 6). Part G is done (`experiments/eikonal/REPORT.md`): multigrid has its name in the code, and the default is as it was. Part E is done, and the direction is chosen (decision 14). Part K is done: the solves run on several ranks. All five points of the done-state are met, 2026-12-30.** This is the detour that decision 10 of `docs/SPRINT-b4-wall-distance.md`
names. The sprint's text, bars, decisions and amendments live here only.

How to read the evidence:

| mark | meaning |
|:--|:--|
| [M] | measured here, with the command or formula. "By hand" means that no script or data is kept yet; the step that repeats it is named |
| [C] | read in code |
| [D] | read in documentation |
| [P] | read in a paper's full text |
| [S] | known only by a summary of a page, not read in full |
| [I] | inferred |

## The done-state

The sprint is done when:

1. **Multigrid is measured against the direct solve and has a name in the code.** A caller can ask for it. The default solver, and every
   mesh the jobs make, are as before.
2. **The solve runs on several ranks** and gives the same field on 1, 2 and 4.
3. **The smooth directions are measured.** The smoothed eikonal's distance and direction, and those of the p form unless it was dropped for
   time, are laid beside the exact ones and Poisson's, in 2D and 3D, with pictures.
4. **The user has chosen the direction product again** (decision 11 of B4). "The exact one stays" is a full result.
5. **Each part is closed with a record,** a failed arm included.

The three parts are G (multigrid), K (ranks) and E (the smooth direction). The sprint can stop after any of them with its record whole.

## What each part is for

- **G.** The generator solves one large linear system for each field. In 3D the direct solver is the limit: about a million nodes in 12 GB.
  Stage C needs more, whatever becomes of the smooth direction.
- **K.** A larger solve than one rank can hold, or a faster one. It is a first step only: the mesh stays whole on every rank.
- **E.** The exact direction jumps by the corner's whole turn between two cells. Poisson's turns smoothly there, but is over 20 degrees off
  on a fifth of the flare's area, at the nose and along the outer boundary. The smoothed eikonal is meant to be smooth at the corner and
  right elsewhere. Nobody whose work was read has measured that.

## The terms

| term | meaning |
|:--|:--|
| direct solve | factor the matrix, then substitute. Exact but for round-off; time and memory grow fast in 3D |
| iterative solve | improve a guess step by step (an iteration) until the equation's miss, over its first size, is under a tolerance |
| CG, GMRES | two iterative methods. CG needs a symmetric positive definite matrix; GMRES does not |
| multigrid | an aid to an iterative solve: smooth errors are removed on coarser copies of the problem, so that the iterations hardly grow with the mesh |
| algebraic multigrid | multigrid that makes its coarser copies from the matrix alone. Three packages are in our PETSc: hypre, ML and GAMG |
| rank | one of several copies of a program that share a job by messages (MPI) |
| exact distance, direction | the two fields `mesh_distance` writes (B4) |
| smoothed eikonal | \|grad d\|^2 - e lap(d) = 1, with d = 0 on the wall. With e = 0 it is the distance's own equation |
| e | a length: how far the smoothing reaches |
| linear form | with w = exp(-d/e) the smoothed eikonal becomes e^2 lap(w) = w, with w = 1 on the wall: one linear, symmetric solve |
| nonlinear form | the smoothed eikonal solved for d itself. Needed when e is not one constant |
| Newton's method, Jacobian | solve a nonlinear equation by a chain of linear ones; the Jacobian is the matrix of each. PETSc's code for it is SNES |
| p form | div(\|grad phi\|^(p-2) grad phi) = -1, phi = 0 on the wall, no flux elsewhere; d = -\|grad phi\|^(p-1) + (\|grad phi\|^p + p/(p-1) phi)^((p-1)/p). At p = 2 it is B4's Poisson distance; as p grows it approaches the exact one |
| soft minimum | -e ln(exp(-a/e) + exp(-b/e)): the smaller of a and b, rounded off where they are about equal |
| band, fan | the region at a corner where the direction turns: a band has the same width all the way out, a fan widens in proportion |
| outer side | every side that is not wall |

## Decisions on record

All are the user's, 2026-12-29. Quotation marks hold the user's words. The rest were picked from options, and the option's text is given.

1. **The detour itself** (B4's decision 10). "We could use petscs significant linear solvers ans snes for the ultimate goal of an ekional
   approximation maybe even with algebraic multigrid. This could be a mini sprint detour after the rest of W". By B4's decision 11 the exact
   direction is the product until this sprint has reported.
2. **The equation.** The user's kickoff offered a "modified P form https://honee.phypid.org/doc/auxiliary/"; then picked "Eikonal, p as 2nd arm
   (Recommended)": the smoothed eikonal as decision 10 has it, with the exact distance given on the outer boundary; HONEE's p form
   (p = 2, 4, 8 ...) added as a second arm on the same Newton code, measured beside it, and the first thing dropped if time runs short.
   Changed by decision 6: the exact slope takes the place of the exact distance on the outer boundary, and p goes no further than 8.
3. **The bars.** "Bars on solves. Memory is negotiable if scalable with mpi. We can run on NCAR HPC if needed". The option it answers: multigrid
   must give the direct solve's field and reach two million nodes in 3D within 20 GB; each new solve must match an exact field of its own
   equation; how good the smooth direction is gets measured and pictured, and the user chooses after.
   Read here, and confirmed (decision 6): the 20 GB is no longer a bar; memory is reported, with how it grows.
4. **The size of part G.** Picked "Record, light tuning (Recommended)": a kept record over three packages, three cell types, sizes up to two
   million nodes in 3D and three first-cell heights; at most a dozen settings that the documentation names; then a named choice in the
   code, with the default solver unchanged.
5. **Several ranks.** Picked "A step in this sprint": after multigrid has its named choice, the solve is made to run on several ranks, tested
   to give the same field on 1, 2 and 4 ranks, and timed on this machine's 12 cores as a finding. This lifts B4's limit of one rank.
   Runs at NCAR wait for the user's word.
6. **The plan is agreed.** "Agreed on all. P 16 is maybe even too aggressive". Asked, and so agreed: the exact slope on the outer boundary as the main choice, with the
   exact distance as one of the four ways of E2; no fixed limit on memory; a step on ranks that leaves the mesh whole on every rank; the p form dropped first if
   time runs short; the name `experiments/eikonal/`; and a status line and an amendment in `docs/PLAN.md`. p = 16 was proposed as the furthest.
   Read here from the second sentence: **p = 2, 4 and 8, and no further.**
7. **G2's settings, and A1 on QUAD9.** "I agree, let's proceed with G2". Asked, and so agreed: the twelve settings and the five meshes of G1's report; A1 is read only on meshes whose own error is over 1e-9, since finer QUAD9 meshes are too near round-off; and a few
   lines in `time_poisson.C` that write its field.
8. **What goes into G3.** "Yes I agree with the g3 plan and commit". Asked, and so agreed: ML on its defaults and hypre by setting 11 of the report both go through G3; the tolerance is 1e-10 on QUAD4 and HEX8 and 1e-13 on QUAD9. Which of the two is named in the code is not decided yet.
9. **The package is hypre,** by setting 11 of the report. "Yes on all 3 questions. I'd like to be able to fall back to gamg but we don't need to worry about anything special right now". The three: hypre is named in the code; G4 also moves the lookup of the first cell in `solve_laplace` before its loop, which changes no result;
   and G3's commit. Read here: GAMG is to be had by PETSc's option `-pc_type gamg`, on its defaults, with no code of its own.
10. **Part E comes before part K.** "Commit, then handoff for part E please. I'd like to then conclude with K". So the order is E1 to E7, then K, which closes the sprint. E needs part G only. Where E4 speaks of a test on 2 ranks "if part K is done", that test moves to K.
11. **S1 is judged by the root mean square** (2026-12-30). "Yes I am", to: "Are you happy to judge S1 on the typical error". The test goes on watching the largest error too, with a lower bar in the two places that E1's report names.
12. **The outer side gets the exact slope** (2026-12-30). "Yes to both", to: "Do you agree that E3 uses the exact slope on every side that is not wall?" and to E2's commit. Read here: E4 and E6 use it too, as E2 was to decide for E3 to E6; the p form can not take it.
13. **The rest of part E is one run** (2026-12-30). "Can we replan E as a single sprint with compact and not handoff for each step?" How it is run is under "Part E" below. "Yes please", to: "Shall I run E3 to E6 this way, starting now, with one local commit to `main` after each step (this plan change goes in with E3's) and no push?"
14. **The smooth direction is the nonlinear form's** (2026-12-30). "I think s." and then "Yes", to: "Shall I go ahead on that basis: E4's form with 10% as the default, and the p form kept only as a tested comparison?" So: e = sqrt(floor^2 + (eps d)^2), eps a setting, 0.1 by default; the p form keeps its code and test and is not offered.
    It answers the looking-again that decision 11 of B4 asked for. The exact distance stays the distance. Making the direction a product comes after this sprint.

## What is known at the start

### Multigrid, by options only

Poisson's field over a wall, first cell 1e-5, CG, the code's own tolerance of 1e-13. [M, by hand: one run each. The two large sizes ran four side by
side, so a time is loose. G1 repeats it from a kept script.] The direct column is from `experiments/b4-wall-distance/REPORT.md`.

| mesh | direct | hypre | ML | GAMG |
|:--|:--|:--|:--|:--|
| HEX8, 15,625 nodes | 1.08 s | 0.41 s, 27 iterations | 0.15 s, 28 | 0.18 s, 70 |
| HEX8, 912,673 | CHOLMOD 139 s, 11.8 GB | 116 s, 4.44 GB, 71 | 17.7 s, 1.30 GB, 70 | not run |
| QUAD4, 33,153 | 0.16 s | 0.40 s, 55 | 0.26 s, 56 | 0.28 s, 137 |
| QUAD4, 2,100,225 | CHOLMOD 18 s, 3.2 GB; LU 51 s, 4.6 GB | 29.3 s, 2.71 GB, 67 | 24.1 s, 1.88 GB, 81 | not run |

```sh
bin/dev build/experiments/time_poisson hex8 96 1e-5 -ksp_type cg -ksp_max_it 2000 -ksp_converged_reason -pc_type ml       # or hypre, gamg
bin/dev build/experiments/time_poisson quad4 1024 1e-5 -ksp_type cg -ksp_max_it 2000 -ksp_converged_reason -pc_type ml
```

- In 3D, ML at its defaults is about 8 times faster than CHOLMOD on a ninth of the memory. hypre at its defaults is hardly faster than
  CHOLMOD. In the plane neither beats CHOLMOD.
- From the smaller HEX8 mesh to the larger, ML's time grows as N^1.17 and hypre's as N^1.39 [worked out from the table]. So bar A2 below is
  one that hypre at its defaults misses.
- The iterations do grow, from 28 to 70 in 3D.
- The error against the exact field is the direct solve's in every digit printed. The two fields themselves were not compared.
- Without `-ksp_max_it` the code's limit of 50 iterations stops hypre on the small QUAD4 mesh.
- No page read says anything on thin cells or quadratic cells [D]. Those are the cells we have.

### What the closed forms say about the smoothed eikonal

Checked again for this plan from the formulas, by scratch scripts. [M, by hand, no mesh of ours; E1 and E2 repeat it from kept ones.] **Three of
these change what the planning session had assumed.**

- **Over a curved wall** of radius 1 with the outer side far off, d is too long by (e/2) ln(r) on a circle: 4.9% near the wall for e = 0.1, 1.5% for 0.03, 0.5%
  for 0.01. A nose whose radius is not much larger than e is badly served by one constant e [I].
- **At a compression corner of 30 degrees,** far from the corner's point, d is the soft minimum of the two walls' distances. The direction's turn is nine tenths
  done within 5.7 e either side of the bisector: a band 11 to 12 e wide.
- **Changed: near the corner's point it is a fan, not a band.** Between the walls, 150 degrees apart, nine tenths of the turn takes 114 degrees
  at a distance of e from the point, 80 at 3 e, 41 at 10 e and 19 at 30 e; within e of the point it fills nearly the whole corner. The distance on the bisector is short by
  17% at e and 5% at 10 e. (e^2 lap(w) = w by differences in polar coordinates, 301 angles by 700 radii.) The soft minimum misses this, since it is not 1 on the wall.
- **Changed: giving the exact distance on the outer side does not cure it.** The smoothed d wants to be longer there than the exact one, by an amount in
  proportion to e, and must come back to it within a layer about e thick. So the slope of d at the outer side does not improve as e shrinks. For small e
  it tends to -1 + 2/sqrt(R) on a circle of radius 1 in one of R, and -1 + 2/R on a sphere, where 1 is right:

  | outer side at | circle | sphere |
  |:--|--:|--:|
  | 2 | 0.41 | 0 |
  | 4 | 0 | -0.50 |
  | 6 | -0.18 | -0.67 |

  Where the outer side is not parallel to the wall, a wrong slope is a wrong direction, and a negative one points back at the body. The shock is just inside that side on
  our meshes. No flux, for comparison, gives a slope of 0 there always.
- **Instead: give the slope, from the exact direction** (decision 6). We have the exact direction at every node, so on each outer side ask for
  dd/dn = n . (exact direction), which in w is e dw/dn + (n . direction) w = 0. It is linear, keeps the matrix symmetric, and over a
  flat wall it is exact whatever the outer side's tilt. A plane of symmetry gets no flux by the same rule, with no need to name it. Where the distance
  falls on the way out, n . direction is negative and the matrix may cease to be positive definite: E2 looks for such sides. [I]
- A published condition, dd/dn = 1, as if the direction were the outer side's normal [S], is 3 degrees off for a tilt of 30 and 19 for a tilt of 60, over a flat wall.
- **How small e can be, on a mesh.** On linear cells in one dimension w goes negative between nodes once e is under 0.41 of a cell (1/sqrt(6); 0.40 fails and 0.41
  does not). What counts is how far d changes across a cell in any direction, so also across a cell's long side wherever that is not parallel to the wall [I].
- **How small e can be, by digits.** A solve to 1e-13 leaves w no digits beyond about 30 e (ln 1e13), so one constant e must be at least about a thirtieth of the
  furthest distance. At 700 e, w is under the smallest double. Whether a direct solve does better, digit for digit, is not known. [I]

So the linear form is cheap but coarse. To turn sharply near the wall and gently far off, e must grow with the distance, which is nonlinear: |grad d|^2 = 1 + G lap(d) with G = eps d [P: Tucker
et al.], with a floor at the wall. Over a curved wall its error in the distance is then about eps y / (4 R) of y, nothing at the wall [I], and its turn at a corner is a fan all the way out [I].

### What is known of the p form

- d on a circle of radius 1 within one of 2 is too long by at most 15% at p = 2, 5.7% at 4, 2.5% at 8 and 1.2% at 16; on a sphere 35%, 12%, 5.4% and 2.5%. [M, by
  hand, from the exact field below; E5 repeats it] So p = 8 is good for the distance on a circle, if it can be solved.
- The paper that brought it shows p up to 10 [P: Belyaev and Fayolle 2015], and its authors later call that solve "limited to small values of p" [P]. HONEE's own study tried 2, 4, 8 and 16 and found the larger ones
  hard to solve [S]. Round-off limits what large p can give [P]. **So p stops at 8 here** (decision 6).
- It needs no flux outside for its formula, so the exact slope can not be given to it. Its gradient is nothing where the outer side is concentric with the
  wall, as Poisson's is [I, from W6].
- Its exact field between radii R1 and R2 is an integral: |phi'|^(p-1) = (R2^n - r^n) / (n r^(n-1)), n = 2 in the plane and 3 in space. Near the outer side phi goes as the distance
  from it to the power p/(p-1), which is not smooth. **So order 2 can not be asked of it** for p over 2: about p/(p-1) at the outer side is to be expected [I].

### Several ranks

- The assembly already loops over the rank's own cells. The field's solve refuses more than one rank (`src/field.C`, line 103) and reads its answer
  node by node, which works on one rank only. `write_mesh` refuses too. [C]
- MPICH's `mpiexec` runs in the image on 2 to 12 ranks. The container sees 12 cores and 28.7 GB, and has 64 MB of shared memory. [M: `bin/dev mpiexec -n 12 hostname`, `nproc --all`, `df /dev/shm`]
- PETSc's own LU and CHOLMOD are for one rank [D].

## The bars

**Multigrid.**

- A1. The same field: at sizes a direct solve can reach, the largest difference between the two fields is under a thousandth of the mesh's own error. P1's
  orders stand (B4).
- A2. In 3D, two million nodes on one rank, in time that grows no faster than N^1.3 over three sizes. Memory is reported, with its growth, and has no limit.
- A3. In 3D at 912,673 nodes it is faster than CHOLMOD, both timed alone on the machine.
- A4. A finding: iterations, time and memory against the first cell (1e-3, 1e-5, 1e-7), on QUAD9, and in the plane against CHOLMOD.
- A5. The default is untouched: every job's table and meshes are the baseline's, 75 files here and 56 outside this repository.

**Several ranks.**

- K1. The field on 2 and on 4 ranks is that of 1 rank, to A1's measure, for QUAD4, QUAD9 and HEX8. P1 is met on 2. On 1 rank A5 holds.
- K2. The direct solver on more than one rank is refused, in words that name the choice that works.
- K3. A finding: time, and memory summed over the ranks, on 1, 2, 4 and 8 ranks at two sizes in 3D, with the mesh's share of the memory apart from the solver's.

**The smooth direction.**

- S1. The linear form's w and d against exact fields, over three refinements at a fixed e: order 2 for QUAD4 and HEX8 (within 0.2), 3 or more for QUAD9. The fields:
  cosh((L - x)/e) / cosh(L/e) between a flat wall and a side with no flux; Bessel's I0 and K0 of r/e on a ring; exp(r/e)/r and exp(-r/e)/r in a shell. The test checks each
  against its equation first.
- S2. Over a flat wall with a tilted outer side and the exact slope given there, d = y: by the linear form at S1's orders, by the nonlinear one to 1e-10.
- S3. The nonlinear form with a constant e meets the same exact fields at the same orders. It does not give the linear form's numbers on a given mesh: the two
  differ by their mesh errors, and that difference falls at the same order. Its Jacobian agrees with one made by differences to 1e-6 (`-snes_test_jacobian`).
- S4. The p form at p = 2 gives `solve_poisson`'s field to 1e-10. For p = 4 and up it approaches the ring's and the shell's integral with every refinement; the order is a finding.
- S5. A finding: B4's table (P4) and pictures with the new columns, for the same five shapes, the made-up flare and the double cone. For each direction: its angle
  to the exact one, the share of the flare's area over 5, 10, 20 and 45 degrees off, and how far it turns along one cell's edge, at the corner and anywhere else.
- S6. A finding: how small an e and how large a p our meshes bear, and what fails first.
- S7. A finding: time and memory of each, beside the exact search, which takes 8.3 s at two million HEX8 nodes.

S5 to S7 have no bar because the choice is the user's. No arm fails for being less good than the exact one.

## The steps

One commit each, on the user's word. After each: all tests, and the check named. The baselines (A5) are run after every step that changes `solve_laplace` or anything
else a job uses. New files go to `experiments/eikonal/`, with `data/` and `REPORT.md`.

**Part G: multigrid.**

- **G1. The probe made a record.** To know which package works on our cells before touching any. `poisson_reach.sh` already takes PETSc's options; a script runs it over three packages, three cell
  types, three sizes and three first cells, on their defaults, and prints iterations. No C++. *Check:* the table above comes out again, or the difference is explained.
- **G2. Light tuning.** At most a dozen settings in all, each named in the documentation: hypre's strength threshold and aggressive coarsening; GAMG's threshold, aggressive
  coarsening and smoothing steps; ML's threshold, coarsening scheme, number of levels and use of coordinates. Which ones is decided on G1's table and written down
  before they are run. Then the loosest tolerance that meets A1. *Check:* A1 to A3 for at least one setting.
- **G3. Reach, and real shapes.** 3D to two million nodes; then the made-up flare, the double cone and the box of three walls, with Poisson's field and with the field
  the generator itself uses. *Check:* A2, A4; A1 on the shapes.
- **G4. A named choice in `src/field.h`.** An argument to the solve, direct unless asked. The multigrid choice brings its own method, tolerance and limit on iterations. Options on the command line still reach the solver.
  *Check:* A5, and a test of A1 on the three cell types. **The sprint can stop here.**

**Part K: several ranks.**

- **K. The solve on several ranks.** `solve_laplace` drops its refusal, gathers the field so that every rank returns it whole, and refuses the direct solver there. `time_poisson` prints once.
  The tests run under `mpiexec`. *Check:* K1 to K3. **The sprint can stop here.**
  - **Shared out:** the matrix, the solver's vectors and multigrid's coarser copies, and the work on them.
  - **Not shared out:** the mesh, the numbering that comes with it, and the field handed back, all whole on every rank. So the solver's memory for each rank falls with more ranks, and the mesh's does not: eight ranks hold eight meshes.
  - **Not touched:** making the mesh, the exact search, the gradient, the writer and the jobs. They stay programs of one rank.

**Part E: the smooth direction.**

*How E3 to E7 are run (decision 13).* One session, compacted as it fills, with no hand-off or kickoff between steps.

- **Nothing lives in the conversation only.** Before the next step starts, a step's numbers are in `data/`, its findings in `REPORT.md`, and what it changes is in the amendments here. One local note is kept up to date in place: where the work stands, what is next, what was tried and failed. After a compaction, the note and this part are read again.
- **Commits:** one for each step from E3 to E6, made without asking again, once its check is met or its failure recorded, all tests pass, A5 holds where it applies, and the staged files are scanned. Explicit paths; nothing is pushed.
- **No stop between E3 and E6,** only a short report after each. E4 is tried whatever E3 finds, since one constant e is known to be a compromise.
- **An arm that does not converge is recorded and left.** For E4: a constant e first, then eps d with eps from 1 down to 0.1, each from the last one's field, by a direct solve in the plane. If the constant e does not meet S3, or no eps converges on the corner and the flare, E4 ends there. E5 shares its code, so it is then dropped.
- **It stops for the user** at E6, for the choice of the direction product; and before that only if a bar would have to change, a mesh or the default solve would change, or something private would be needed. E7 follows the choice, with one hand-off, for K.

- **E1. The linear form.** The cheapest smooth direction: one solve, by part G's solver. `solve_laplace` gains a term in phi itself; `-e ln w` and the direction of `-grad w` stand beside
  `poisson_distance` in `src/recover.h`. The tolerance is chosen again, since w needs its digits where it is smallest and Poisson's field does not. *Check:* S1.
- **E2. The outer side, four ways:** no flux; the exact distance given, as picked in decision 2; dd/dn = 1; the exact slope given. First from closed forms by a kept script, then on
  meshes: ring, shell, ellipse, corner. It decides what E3 to E6 use. *Check:* S2, and the table of slopes above.
- **E3. The comparison, first round.** `compare_poisson` and `pictures.py` gain the new column; no second program. e is swept from the smallest the mesh bears. *Check:* the old columns do not
  change; S5 to S7 for the linear form. **The sprint can stop here.**
- **E4. The nonlinear form.** To let e grow with the distance, which the linear form can not. By SNES, with the exact distance as the first guess: a constant e first (S3), then the
  larger of a floor and eps d, with eps from 0.1 to 1 as in the literature [P]. *Check:* S2, S3, and the test of S3 on 2 ranks if part K is done.
- **E5. The p form,** on E4's code: p = 2, 4 and 8, each from the last one's field, with the coefficient softened where the gradient is nothing. A p that does not converge keeps its record. *Check:* S4. **The first thing
  dropped if time runs short.**
- **E6. The comparison whole,** S5 to S7 with every arm, and the pictures. Then the user's choice of the direction product.
- **E7. Close.** The report, the amendments here, and the lines in other files that the user agrees to.

## Not in scope

- B5, stage C, B3's open items, and solver runs.
- Any change to how meshes come out, or to the default solver.
- A mesh split among ranks, and runs at NCAR without the user's word.
- A second Exodus reader or writer; a second comparison program.
- Multigrid on our own nested meshes in place of the algebraic kind.
- Upwind forms of the eikonal, unless E4 fails without them, and then as a finding first.
- p over 8.
- Making the smooth direction a product. That is a decision after E6, and work after the sprint.

## Risks

- **Thin cells.** Iterations may grow with thinness as well as size, and the documentation is silent. Every number above is for a first cell of 1e-5. A4 measures the others. The direct solver stays the default whatever comes.
- **Quadratic cells** have been tried with no package.
- **ML is old code.** If it fails on thin cells or on ranks, hypre tuned or GAMG takes its place. GAMG took twice the iterations on the small meshes.
- **On ranks:** libMesh may cut the mesh across thin columns, which can weaken multigrid's smoothing [I]; the container's 64 MB of shared memory may be too little for MPICH, which `bin/dev` could raise [I]. The mesh's copies may
  use up what the solver saves: K3 shows it.
- **The band may be too wide or too narrow.** One constant e is bounded below by the outer cells and by digits, so the turn takes a third of the gap or so, and a nose smaller than e is lost. E4 is the answer to that, if it converges.
- **Newton's matrix is not symmetric,** and nothing read documents multigrid for it here. A direct solve in the plane is the fallback, and 3D may then stay small.
- **Newton may not converge** for eps that is small against the cells, or for p = 8.
- **There is nothing to check a smooth direction against** but closed forms: no source read measures the direction's error for any of the three equations.
- **The arm may end measured and not used,** as Poisson's did. Parts G and K stand without it.
- **The disk** has 46 GB free. Solves write no meshes; the comparison's text files are removed after the pictures.

## What was read

By the planning session of 2026-12-29.

- **HONEE**, https://honee.phypid.org/doc/auxiliary/, "Wall Distance" [D]: the p form, rising p, multigrid recommended, p = 2 "generally sufficient for turbulence modeling"; no accuracy numbers. Its merge request 159 on
  gitlab.com/phypid/honee [S]: "the dominant error appears to be the approximation itself"; the error values are in pictures only.
- **PETSc 3.26** and **hypre** [D, two long pages in part only S]: the manual's chapters on KSP and SNES, the pages of PCGAMG, PCHYPRE, PCML and SNESNEWTONLS; hypre's page on BoomerAMG. **libMesh**: the headers of `NonlinearImplicitSystem` and
  `PetscNonlinearSolver` in the image [C]. That its nonlinear solve takes PETSc's options from the command line is [S].
- **Belyaev and Fayolle,** "On Variational and PDE-Based Distance Function Approximations", Computer Graphics Forum 34(8), 2015, doi:10.1111/cgf.12611, in the authors' preprint [P]: the linear form, the p form and its
  formula. Every example gives the value on the whole boundary; none has a side with no flux.
- **Fayolle and Belyaev,** Computer Aided Geometric Design 67, 2018, pages 1 to 8 [P]: the largest errors are at the medial axis and at concave angles.
- **Tucker, Rumsey, Spalart, Bartels and Biedron,** "Computations of Wall Distances Based on Differential Equations", AIAA Journal 43(3), 2005, doi:10.2514/1.8626, in its forms as AIAA paper 2004-2232 and NASA
  TM-2003-212680 [P]: G = eps d; upwind differences; the distance short at concave corners. The range 0.1 to 1 for eps is from Kakumani, Vadlamani and Tucker, arXiv:2111.09859 [P].
- **Crane, Weischedel and Wardetzky,** "Geodesics in Heat", arXiv:1204.6216, pages 2 to 7 [P]: the linear form used for its direction only; a smaller smoothing does not always help on a fixed mesh.
- **Kuhl,** arXiv:2504.07286 [S]: dd/dn = 1 on open boundaries.
- **Balci, Diening and Storn,** arXiv:2210.06402 [P], and **Loisel,** Numerische Mathematik 2020 [P]: Newton's method for large p.
- **Could not be had:** the AIAA Journal's own version of Tucker et al.; Fares and Schroeder 2002; HONEE's error values.

## What goes into other tracked files

- `test/py/test_docs.py`: this document is a plan and may name files it intends to create. One line, with this document.
- `docs/PLAN.md`: a status line that points here, and one amendment. Agreed (decision 6).

## Amendments

- 2026-12-29. First written, from the planning session's hand-off, on commit 6420141. It departs from the outline put to the user in five places: (1) the exact slope on the outer side is proposed in place of the exact distance,
  and E2 tries four ways, not three; (2) near a corner's point the turn is a fan and not a band; (3) S3 asks the two forms for the same order and not the same numbers; (4) S4 asks no order of the p form over p = 2; (5) A1 is
  read only where a direct solve can reach, so the largest 3D sizes are judged by A2 alone.
- 2026-12-29. Agreed by the user (decision 6), with one change: p stops at 8, where 16 was proposed. 67 of 67 C++ tests and 25 of 25 in Python passed with this document in place.
- 2026-12-29. **G1 is done:** `experiments/eikonal/multigrid.py`, its data and `REPORT.md`. 116 solves, none failed, and the probe's table comes out again to the last iteration. What it changes in this plan: (1) "in the plane neither beats CHOLMOD" holds for
  first cells of 1e-5 and thinner, not for 1e-3; (2) A1 can not be read on QUAD9 at the middle and largest sizes, where two direct solves differ by more than a thousandth of the mesh's own error, or near it: how to read it there is the user's to say; (3) ML's use of coordinates can not be tried by options
  alone, since PETSc ignores it unless the program gives the coordinates; (4) A1 needs `time_poisson` to write its field, which is a few lines of C++ in G2. A dozen settings for G2 are proposed in the report.
- 2026-12-29. **G2 is done:** `experiments/eikonal/tuning.py`, its data and the report's second part. A1 (by subtracting fields) and A3 are met by ML on its defaults and by hypre with a strength threshold of 0.5, HMIS coarsening, ext+i interpolation and at most 4 entries a row; A2 waits for G3. A tolerance
  of 1e-10 is enough on QUAD4 and HEX8, and 1e-13 on QUAD9. Two settings of GAMG were stopped after 400 s on the large mesh. A correction: "No page read says anything on thin cells" is wrong, since PETSc's manual names highly stretched grids among what its parameters may not fix. ML is recommended, with hypre in
  reserve; the choice is the user's.
- 2026-12-29. **G3 is done:** `experiments/eikonal/shape_solve.C` and `shapes.py`, their data and the report's third part. A1 is met on the made-up flare, the double cone, the box and a shell by both packages, and A2 at 2,048,383 nodes: N^1.12 for ML, N^1.16 for hypre. The mesh's own error on a shape is had by cutting its
  cells and solving again. The generator's own field can not be set on the box, whose outer sides touch its walls; the shell took its place. **The recommendation has turned from ML to hypre,** because ML was archived by its makers by the end of 2025, which this plan's risk "ML is old code" did not know. For G4: the lookup of the
  first cell in `solve_laplace` belongs before its loop.
- 2026-12-29. **G4 is done, and part G with it.** `Solver::multigrid` is a last argument of the three solves in `src/field.h`; GAMG is had by `-pc_type gamg`. A test of A1 on the three cell types; A5 on 75 files here and 56 outside. The first cell is looked up once. The first point of the done-state is reached.
- 2026-12-29. **E1 is done:** `solve_smoothed` in `src/field.h`, `smoothed_distance` in `src/recover.h`, `experiments/eikonal/linear_form.C`, `linear_form.sh` and `closed_forms.py`, their data and the report's fifth part. S1 is met in the root mean square. S1 did not say which error it means, and the largest one falls short in two places: w's on the shell with the wall
  inside (order 1.5, at the corner where three cells meet) and d's on QUAD9 over a flat wall (2.95). What it changes in this plan: (1) "How small e can be, by digits" is wrong: the direct solve keeps w right in proportion at 333 e, and multigrid to about 67 e on thin cells with its tolerance at 1e-40; (2) so the cells alone limit e: a linear cell may span about 2.2 e and a QUAD9 about 4 e before w is lost, and at half that d is off by
  1 to 6% of the gap on linear cells and 1% on QUAD9; (3) the direction is to be taken from d and not from w, 2.6 to 11 times closer on waved cells: E3 should do so; (4) E1 repeated the closed forms for the circle, and E2 has the corner's and the outer side's still to repeat.
- 2026-12-30. **E2 is done:** a side term in `solve_laplace`, the outer side in `solve_smoothed`, `experiments/eikonal/outer_side.C` and `outer_side.sh`, the closed forms, their data and the report's sixth part. **The exact slope is recommended for E3 to E6.** S2 is met for the linear form, on meshes whose cells span less than e; HEX8 with the top at 60 degrees and leaning ends meets it on the finer pair only,
  and the test holds HEX8 at 45. The table of slopes comes out again from the formula and on the ring; on the shell its signs do, and not its digits. What it changes in this plan: (1) the fear that a negative slope spoils the matrix is lifted over a convex body by a short argument, and by Cholesky in every case tried; no outer side here has such a slope; (2) the exact slope jumps where a
  corner's bisector meets a tilted outer side, and the smoothed direction is up to 7 degrees off there, within 0.4 e of the side, on any mesh; (3) dd/dn = 1 is as good up to a tilt of about 20 degrees; (4) the corner's numbers now come from an exact integral, and those of the plan stand to a degree.
- 2026-12-30. **E3 is done:** the new column in `compare_poisson` and `pictures.py`, whose old output is unchanged to the byte, `data/compare.txt`, four pictures and the report's seventh part. On the made-up flare the linear form's direction is over 5 degrees from the exact one on 0.9% of the area, for Poisson's 50%. What it leaves for E4 is the nose, up to 18 degrees off at the smallest sensible e. It also
  says: (1) the direction is to be used and the distance is not; (2) at the wall itself no smoothing helps, since the wall turns there; (3) e should be about what the largest cell spans, and not the smallest that keeps w; (4) one two-million-node solve in 3D takes 98 s by multigrid. For part K: MPI itself crashes now and then as a program starts, in UCX's shared memory, when about eleven start at once (the report has the counts); on several ranks that memory is what they talk through.
- 2026-12-30. **E4 is done, and it converges:** `src/nonlinear.h`, S2 and S3 met, `data/compare-growing.txt`, three pictures and the report's eighth part. A constant e and every eps from 1 to 0.01 converge on every shape in 3 to 5 steps, so E5 stays in. Differences from the plan: (1) e is the square root of the
  sum of the squares, not the larger of the two, whose jump in slope stops Newton's method; (2) HEX8 starts from 16 cells in S3; (3) 3D is in reach too, by GMRES and multigrid with an incomplete factorisation as smoother: two million nodes in 64 s. **For E6:** a floor of 0.1% of the furthest distance, and eps of 0.05 and
  0.2. **Correction to E3's entry:** its two-million-node solve takes 55 s, not 98; the machine was busy the first time.
- 2026-12-30. **E5 is done, and p = 2, 4 and 8 converge everywhere:** S4 met, `data/compare-power.txt` and the report's ninth part. At p = 8 the direction is over 5 degrees off on 10% of the made-up flare, for E4's 1.5% at eps = 0.05, and up to 46 degrees off along the outer side. It also mends a crash in E4's code, in hypre's
  multigrid when there was nothing to solve or the command line chose another preconditioner.
- 2026-12-30. **E6's comparison is done,** the report's tenth part, with pictures of every arm. Recommended there: the nonlinear form with a floor of 0.1% of the furthest distance and eps as a setting, 0.1 by default. **The choice is the user's and is open.**
- 2026-12-30. **E7: part E is closed** with decision 14. Points 3 and 4 of the done-state are met; 1 was met by part G; 2 is part K's. Added on the way: (1) with a floor of 0.01% in place of 0.1% the nonlinear form is level with the p form in angle at the double cone's tip and better on the flare, `data/compare-floor.txt`, so the floor should be a setting too; (2) "the p form
  can not take it", in decision 12 and in "What is known of the p form", is wrong: a flux made of the exact distance fits its formula [derived, not run; the report's part E7]; (3) HONEE's page was read again [D], and its code [C]: p = 2 alone by default, no flux on every side that is not wall, as this plan had it.
- **For part K:** `solve_nonlinear` refuses more than one rank as `solve_laplace` does, and the test of S3 on 2 ranks moves there (decision 10).
- 2026-12-30. **K is done, and the sprint's work with it:** `solve_laplace` and `solve_nonlinear` run on several ranks, six tests under `mpiexec`, `experiments/eikonal/ranks.sh`, `data/ranks.txt` and the report's last part. K1 and K2 are met on 2 and 4 ranks, S3 on 2, and A5 on one: 75 files here and 56 outside. K3: two million nodes in 12 s on 8 ranks for 41 s on one, the iterations level;
  the solver's memory stays at 3.5 GB in all, and the mesh's copies grow by about 1 GB a rank. What it changes in this plan: (1) of the risks "On ranks", thin columns cut by the ranks did not weaken multigrid, ML was not tried since hypre was chosen, and shared memory was near its limit at 8 ranks, so `bin/dev` now gives 1 GB; (2) the p form and `coming_in` were
  made right on ranks too, which the plan did not name; (3) the p form at p = 4 on QUAD9 by multigrid runs out of iterations, on one rank as well. It is recorded and left.
