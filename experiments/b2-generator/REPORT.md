# B2: the generator

Layers along the lines of a field, from a wall's outline to a family of nested meshes, measured where the answer is known, and the
planar cylinder set beside its existing meshes. 2026-12-28.

**To repeat it:** build as the README says, then

```sh
bin/dev build/test/cxx/test_spacing      # data/spacing.txt
bin/dev build/test/cxx/test_lines        # data/lines.txt
bin/dev build/test/cxx/test_generator    # data/generator.txt, 30 s; a group's name after it runs that group alone
```

All three are tests and run under `ctest`, the generator's groups side by side.

**Terms.** A *column* is a line of nodes from the wall out, a *layer* a line of nodes along the wall. The *field* is 0 on the body and
1 on the far surface. *Field columns* counts the node spacings along the body in the mesh the field is solved on, which is not the
mesh that is made. *Tilt* is the angle between a column and the field's line through the same point; *lean* is the exit column's angle
from the wall's normal, upstream. The *nose layers' angle* is the solver's axis rule: how far from a right angle a layer meets the
line of symmetry, by the parabola through its first three nodes, with a limit of 0.1 degree. *Level* is used of the field, and of a
family of meshes: -1 is the coarsest, and each next one halves every cell.

## The gate

The bars were stated to the user and accepted before anything was built.

| bar | found | |
|:--|:--|:--|
| concentric circles, the exact polar mesh: 1e-10 of the radius on even wall nodes, 1e-6 on uneven | 6.3e-12, 1.1e-11 | met |
| off-centre circles, 96 field columns: nodes within 1e-7; confocal ellipses: within 2e-6 | 3.5e-8; 1.6e-6 | met |
| their orders: 2.7 | 3.98 to 4.12; 3.86 to 3.96 | met |
| outer boundary by the field's level, on the ellipses: the confocal ellipse to 2e-6 | 2.6e-7 | met |
| outer boundary by distance: the true offset to 1e-10, rounded at convex corners | 1.3e-15 | met |
| the exit's lean, half a cylinder with an extension: A1's 4.6, 14.1 and 21.4 degrees within 0.2 | 4.63, 14.08, 21.37 | met |
| the tracer on exact fields: 10 times its tolerance; the start at the wall: order 2.7 | 1.3 times at most, 0.1 at the tolerance used; orders 3.98 and up | met |
| corners, 30 degrees of compression and 55 convex: the corner's column on the bisector to round-off | 1.7e-16 within the corner's own field | met |
| the next column, 10 and 100 wall spacings up: within 1 degree and 3% of the exact law | 0.19 degrees, 0.7% | met |
| sliding with a cap of 0: the field's lines | the same | met |
| tilt over the cap by no more than 0.2 degrees; no cell turned over; wall nodes unmoved | 0.01 over at caps of 10, 20 and 30 | met |
| a corner graded 100 to 1, cap 20, 100 spacings up: evened to 2 to 1 | 1.74 | met |
| first cell as asked to 1e-6, from stations or a cell Reynolds number | 3.5e-8 by chords, 1e-14 along the column | met |
| cells at the shock no larger than asked; growth never over the rate; with too few layers a refusal that names the number | 0.83 to 1.00 of the size; yes; yes | met |
| nesting to 1e-12 | exact | met |
| axis rule, 24, 48 and 96 columns on a half body: 0.1, 0.02, 0.0025 degrees; the lines add at most a tenth | 0.0995, 0.0123, 0.0015; they add nothing in the digits printed | met |
| every mesh: no fault, wall nodes on the outline to 1e-12, a mirrored outline gives the mirrored mesh | yes; 7.1e-12 | met |
| the cylinder: those bars, scaled Jacobian 0.86, no nose cell larger than today's | 0.984 or more; 0.72 of today's | met |

The axis rule's margin is thin at 24 columns, 0.0005 degrees. It is the wall spacing's doing and falls with its cube.

## The cylinder

Its wall nodes, layer counts, outer boundary and, at five places on a half, first cells are those of its existing meshes; the
columns between are the generator's (`test/data/cylinder.txt`). In brackets, the existing meshes.

| level | scaled Jacobian | largest nose cell, m | nose layers' angle | largest turn of a layer at a node, degrees | growth |
|--:|:--|:--|:--|:--|:--|
| -1 | 0.984 (0.861) | 1.37e-3 (1.91e-3) | 0.0746 | 4.11 (2.25) | 1.210 (1.191) |
| 0 | 0.987 (0.862) | 6.85e-4 (9.57e-4) | 0.0396 | 2.83 (1.53) | 1.100 (1.091) |
| 1 | 0.988 (0.861) | 3.43e-4 (4.79e-4) | 0.0208 | 1.39 (0.61) | 1.049 (1.047) |
| 2 | 0.989 (0.861) | 1.71e-4 (2.39e-4) | 0.0101 | 0.45 (0.28) | 1.024 (1.024) |

All four levels, 160,801 nodes on the finest, take 1.4 s. The two halves mirror each other to 8.6e-7 of the radius, the field's own
accuracy, since its nodes are not laid out symmetrically about the nose.

**Where it differs, and why.**

- **It covers less.** The exit column leaves the wall at the same node and leans upstream by up to 49 degrees, so it meets the outer
  boundary at (0.083, 0.239) m and the existing one at (0.124, 0.286). The new mesh has 83% of the existing one's area; columns end
  up to 7.5 of level 0's columns away from today's. A field line meets the outer boundary squarely, and that boundary runs off at 45
  degrees there. The plan's decision 7 has the lean as wanted, and the user, shown both sets of columns: "Cylinder's new exit looks
  beautiful by the way" (2026-12-28). What the smaller area does to a flow solution has not been measured.
- **Layers turn more sharply**, 1.6 to 2.3 times as much from one node to the next. Later the same day most of
  it was traced to the first cells' curve, whose slope changes at once at its stations (`experiments/heg-cylinder/REPORT.md`).

## What was found on the way

1. **A far surface with a corner over a compression corner spoils the field.** The offset of a compression corner is itself a corner,
   pointing at the body, and a field held at 1 there is singular: lines run together: a scaled Jacobian of 0.11,
   and 0.05 with twice the field columns. The field is now 1 on a slightly larger surface with that corner rounded, and the columns are cut at
   the true offset. Doubling the field mesh then changes nothing in the measures. A first cure, field columns that part on
   their way up from a corner, was no longer worth its code after that (skew 42.7 degrees without it, 41.3 with) and was taken out.
2. **The field's columns have to follow the wall's curvature.** Shared out evenly by arc length, the ellipses' nodes were 4.1e-5 off at 96
   field columns, twenty times the bar. Half by arc length and half by the wall's turning: 1.6e-6. The curvature has to be
   smoothed first; a curve through points has kinks in it.
3. **Solving twice did not pay.** An arm that solved again on columns following the first lines, themselves even, gave 2.2e-5 on the ellipses, for twice
   the work. It was taken out.
4. **A level is smooth in its own arc length and in nothing else.** Splined in the columns' number, as in the Python, slid columns above
   a sharp nose were jagged and ended 9e-5 off the outer boundary, and QUAD9 cells turned over on the finest level. Splined in arc
   length they are smooth, and the tilt keeps to its cap within 0.01 degrees, from 0.13.
5. **Sliding evens each side of a corner by itself,** since the corner's column is held. At the double cone's compression corner, 0.8
   up, the gap jumps from one side to the other by 1.01, 1.30 and 1.95 times at caps of 10, 20 and 30 degrees, where unslid columns
   match. No bar covers it. Left so for now, on the user's word; B3 looks at it again.

The numbers of the arms not kept are in `data/arms.txt`.

## What the tests are worth

24 bugs were planted one at a time in copies of the source. The tests caught 17 at first. Of the 7 they missed, 5 led to new tests
that catch them: the direction beside the line of symmetry (twice), the neighbours' ratio on finer levels, the corners' columns under
sliding, and the conjugate function on the wall. One was in the code for parted columns, since taken out. The last changes nothing: it
is in the copy of a held column, which the generator does not use.

## Not covered

- The shock is a made-up curve. Finding one in a flow, and the loop, are B5.
- No solver has run on these meshes.
- A cell Reynolds number is held on the level named, and halves with each level finer.
