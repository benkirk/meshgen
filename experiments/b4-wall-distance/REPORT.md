# The wall distance

Sprint B4 (`docs/SPRINT-b4-wall-distance.md`): the program and four shapes (step W4), then the search's time (step W3). That the distance and direction are right is
shown by the tests, against shapes known in closed form; what is here on the shapes is a diagnostic. The Poisson arm (W5 to W7) is not here yet.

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
