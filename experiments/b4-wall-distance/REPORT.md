# The wall distance

Sprint B4 (`docs/SPRINT-b4-wall-distance.md`): the program and four shapes (step W4), then the search's time (step W3), then the first piece of
the Poisson arm (step W5). That the distance and direction are right is
shown by the tests, against shapes known in closed form; what is here on the shapes is a diagnostic. The Poisson direction (W6, W7) is not here yet.

## The program

```sh
bin/dev build/mesh_distance FILE OUT 1        # the wall's side sets, by number, one or more
```

It writes FILE's mesh to OUT, unchanged, with the nodal fields `wall_distance`, `wall_direction_x`, `wall_direction_y` and, in 3D, `wall_direction_z`. The direction
is one unit vector at each node, in the mesh's own axes, from the nearest point of the wall to the node; on the wall it is the wall's normal, into the mesh. Fields that
FILE has are kept, at their last time step. It reads OUT back and compares every bit, and refuses a mesh with faults and an OUT that is there already.

- **Name the body only.** A plane of symmetry or an axis named as wall would be measured from too. The program prints every side set and whether it was taken as wall.
- **Where a wall ends the direction on it is from one side only.** On the HEG cylinder, the flare and the double cone the wall is straight at its ends and nothing is lost.
  On the shell of 16 by 16 cells it is off the radius by up to 5.1 degrees at the wall's edge, and halves with the cells. [measured: the test "wall distance: spheres"]
- libMesh prints a warning that some code of its own is "untested, experimental" when a file's fields are read. The tests compare what is read, bit for bit.
- The companion solver has not read such a file yet.

## Four shapes: the way along a column, against the distance

**What was run,** 2026-12-29, 11 s once the meshes are made:

```sh
bin/dev experiments/baseline.sh out/meshes
bin/dev experiments/b4-wall-distance/shapes.sh out/meshes out/distances       # data/shapes.txt
```

Our meshes know the way from the wall to a node along its column. It is the distance only if the column is straight and square to the wall, and is longer otherwise. A solver
that takes it for the distance is wrong by the difference. Finest levels; lengths in m but for the shell, whose radii are 1 and 2. [measured]

| shape | nodes | furthest from the wall | longer by at most, within 0.1% of that | within 1% | within 10% | anywhere | by over 1%, of all nodes off the wall | program's time, s |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|
| HEG cylinder | 204,425 | 0.0566 | 0.0001% | 0.008% | 0.50% | 9.8% | 30.1% | 1.7 |
| flare | 684,873 | 0.0296 | 3.5% | 4.9% | 8.1% | 8.1% | 18.4% | 4.6 |
| double cone behind a block | 908,901 | 0.0356 | 4.2% | 4.3% | 4.3% | 24.1% | 30.8% | 6.1 |
| shell, one mesh | 18,785 | 1 | 0 | 0 | 0 | 0 | 0 | 0.7 |

- **Never shorter:** by 2e-16 of the shell's size at most, round-off. No way is shorter than the distance, so a distance that is too long somewhere could show here.
- **At a 30 degree compression corner the first cell's column is 3.5276% longer than the cell is high** on every level of the flare, and 3.5271% on the double cone, whose
  corner is drawn from rounded points. The column goes up the bisector, 15 degrees off each wall's normal, and 1/cos(15 degrees) - 1 is 3.5276%. A finer mesh does not change it.
- **The flare's 8.1%** is at the leading edge, 1.8 mm over the wall, and 4.9% within 0.3 mm. **The double cone's 24.1%** is the exit column's outer end: that column leans forward,
  and the wall nearest to its end is well upstream of its foot. **The cylinder's 9.8%** is over the flats, whose columns bend forward.
- **None of it falls with refinement.** On the cylinder and the flare each number is the same on the three levels to within 0.1 of a percent. On the double cone near its shoulder it
  grows a little, 3.95%, 4.19% and 4.26% within 1%, and is 24.11% anywhere on all three.
- On the double cone 268,128 nodes are over the axis ahead of the tip and on no column from the wall. Their distance is from the tip.
- **The shell** has straight columns square to the wall and agrees to round-off, as a sound program must.

The same program gives what checks kept outside this repository did by hand: the first cells' heights, now as distances; the cells along the wall; and the room
between a case's front and the outer boundary, square to the boundary and not along a column: 1.7 mm at the least on the flare, 2.2 mm on the double cone. First cells
against a table of limits are not here: the table is the case's.

## The search's time

**What was run,** 2026-12-29, alone on a machine of 12 cores, on one of them, in the image `etc/image` names, about 50 s:

```sh
bin/dev build/experiments/time_search
```

It takes a quarter of an annulus (QUAD4, QUAD9) or a sixth of a spherical shell (HEX8) between radii 1 and 2, columns turned by 0.3 radians on the way out, the
first cell 1e-5 tall, on three sizes with twice the cells each way. The time is the least of three, and holds all of the work.

**Bar X7: the time grows no faster than N^1.2 with the nodes N.** Met. [measured, `data/time-search.txt`]

| cells | nodes | wall sides | time, s | grows as |
|:--|--:|--:|--:|:--|
| QUAD4 | 131,841 | 512 | 0.046 | |
| | 525,825 | 1,024 | 0.188 | N^1.02 |
| | 2,100,225 | 2,048 | 0.788 | N^1.04 |
| QUAD9 | 131,841 | 256 | 0.076 | |
| | 525,825 | 512 | 0.329 | N^1.06 |
| | 2,100,225 | 1,024 | 1.353 | N^1.02 |
| HEX8 | 35,937 | 1,024 | 0.110 | |
| | 274,625 | 4,096 | 0.932 | N^1.05 |
| | 2,146,689 | 16,384 | 8.283 | N^1.06 |

On the smallest of each the plain search takes 1.96, 0.79 and 5.73 s and gives the same distances and directions to the bit.

**A first tree missed the bar:** N^1.25 on QUAD4 and N^1.29 on HEX8, and 23.5 s on two million nodes. [measured, `data/time-search-boxes-along-axes.txt`] Its boxes
were along the axes. Such a box about a slanted piece of wall is as thick as the piece is long, so on a finer mesh more and more boxes are nearer than the
nearest wall point and must be opened: for sides of length h, those within an angle of about sqrt(h), which is a number that grows as N^(1/4) in the plane and
N^(1/3) in space. [inferred, and it agrees with the two orders] The boxes are now turned to face as their piece of wall does, and are as thick as it bulges.

## The Poisson arm: the method's own error

Solve lap(phi) = -1 with phi = 0 on the wall and no flux elsewhere; then d = -|grad phi| + sqrt(|grad phi|^2 + 2 phi) is a distance, exact over a flat wall only. About a
circle or a sphere phi is known, so what the formula gives can be had with no mesh at all. d over the true distance y, minus 1; the wall's radius is 1. [measured, `data/circle.txt`]

```sh
python experiments/b4-wall-distance/circle.py       # after source etc/config_env.sh
```

| wall | the other side at | y = 0.01 | y = 0.1 | y = 0.25 | worst |
|:--|--:|--:|--:|--:|:--|
| circle | 2 | +0.50% | +4.6% | +9.9% | +15% at y = 0.66 |
| | 6 | +0.50% | +4.8% | +11% | +50% at y = 2.55 |
| | 0.5, inside | -0.49% | -4.4% | -8.9% | -11% at y = 0.42 |
| sphere | 2 | +1.0% | +9.6% | +22% | +35% at y = 0.65 |
| | 6 | +1.0% | +10% | +25% | +152% at y = 2.52 |
| | 0.5, inside | -0.98% | -8.2% | -16% | -20% at y = 0.42 |

The circle's rows are those of the sprint's plan, now from a kept script. **On a sphere it is about twice as far off as on a circle.** Near the wall it is y / 2 times the sum of the wall's two curvatures.
[the circle's y/2: the plan; the sphere's: read off the table]

## The order of the solve: bar P1

**Met.** The computed phi against the exact one. [measured: the test "Poisson's field over a wall", in `test/cxx/test_field.C`]

| cells | mesh | wall | order of the largest error, over three refinements |
|:--|:--|:--|:--|
| QUAD4 | a ring, columns turned by 0.3 radians; 32 to 256 node spacings round it | inner | 1.99, 2.00, 2.00 |
| | | outer | 2.00, 2.00, 2.00 |
| QUAD9 | the same | inner | 3.96, 3.99, 3.99 |
| | | outer | 3.79, 3.91, 3.96 |
| HEX8 | a sixth of a shell; 4 to 24 cells each way | inner | 1.94, 1.98, 2.00 |
| | | outer | 1.90, 1.87, 1.85 |

The last row settles, and does not go on falling: 1.87 from 32 to 64 cells with even layers (`data/poisson-thin-cells.txt`), and 1.84 with the test's own layers [by hand, not in `data/`]. The largest error is at the piece's four corners, where three
cells would meet in the whole shell. The root mean square over the nodes has order 2.00.

**Thin cells do no harm.** With first cells of 1e-3, 1e-5 and 1e-7, the last 30,000 times longer than tall, the error falls with each refinement at order 2.0 to 2.5 for QUAD4 and HEX8, but for 1.7 on the coarsest shell with
the thinnest cells, and at 3.8 or more for QUAD9. It is larger for a thinner
first cell on as many layers, since those further out are then taller. [measured, `data/poisson-thin-cells.txt`]

## How far a direct solver reaches: finding P5

One solve a run, first cell 1e-5, between radii 1 and 2. The most memory the program had, and the time of assembly and solve on one core. [measured, 2026-12-29, `data/poisson-reach.txt`]

```sh
reach=experiments/b4-wall-distance/poisson_reach.sh
bin/dev $reach quad4 1e-5 20 "256 512 1024"         # the same for quad9
bin/dev $reach hex8 1e-5 20 "16 32 48"
bin/dev $reach hex8 1e-5 20 "16 32 48 64 80 96 112" -pc_type cholesky -pc_factor_mat_solver_type cholmod      # and quad4 with these options
```

| cells | nodes | PETSc's own LU, as the code asks: time, memory | CHOLMOD: time, memory |
|:--|--:|--:|--:|
| QUAD4 | 525,825 | 6.4 s, 1.1 GB | 2.0 s, 0.9 GB |
| | 2,100,225 | 51 s, 4.6 GB | 18 s, 3.2 GB |
| QUAD9 | 2,100,225 | 47 s, 4.5 GB | not run |
| HEX8 | 35,937 | 6.9 s, 0.40 GB | 0.7 s, 0.23 GB |
| | 117,649 | 72 s, 1.8 GB | 3.9 s, 0.9 GB |
| | 274,625 | not run | 15 s, 2.4 GB |
| | 531,441 | | 51 s, 5.9 GB |
| | 912,673 | | 139 s, 11.8 GB |
| | 1,442,897 | | not run: 21 GB expected, over the limit of 20 |

- **In the plane it reaches two million nodes** in under a minute.
- **In 3D it does not.** The LU's time grows as N^2.0: about 6 hours and 75 GB at two million nodes [inferred from the last two sizes]. CHOLMOD, which uses that the matrix is symmetric, takes an eighteenth of
  the time at 117,649 nodes and reaches about a million in 12 GB; two million would want some 35 GB [inferred]. The exact distance takes 8 s there.
- **CHOLMOD is in the PETSc of the image already** and is chosen by the two options above, with no change of code. The answers agree in every digit printed. The code still asks for LU: another solver would move the last digits of
  every mesh the generator makes, which is the user's to decide.
- At 35,937 nodes UMFPACK took 2.4 s and 0.8 GB, and SuperLU 25 s and 1.2 GB. At 117,649 UMFPACK stopped, saying that it was out of memory. [measured once, by hand; not in `data/`]
- Up to five solves ran side by side, on 12 cores. One HEX8 size took 5.6 to 6.9 s over the runs, so a time is good to about a fifth.
