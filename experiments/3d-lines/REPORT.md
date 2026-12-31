# Volumes grown from a surface along the field's lines

Steps L1 to L4 of `docs/SPRINT-3d.md`: a closed surface of quads becomes nested volumes of HEX8. Run 2026-12-31 on ellipsoids and spheres, where the lines are known exactly. The terms are the sprint's. Every number
here is measured, by the commands below, but where marked.

![Two volumes with an eighth taken out](figures/cutaway.png)

## In short

| bar | what it asks | found | |
|:--|:--|:--|:--|
| V1 | no faults on three nested levels | none on 12 levels: ellipsoids and spheres, finest 48 and 64 quads along a face | met |
| V2 | wall and outer nodes on their shapes to 1e-12 of the body's size; levels nested to the bit | 5e-16 at most; nested to the bit | met |
| V3 | ellipsoids: direction and line's end of order 1.8 by r.m.s. | direction 2.00 and 1.99, line's end 1.93 and 1.87 | met |
| | the largest at a line's end of order 1.3 | 1.45 and 1.62 | met |
| | and under 5% of a spacing on the finest | 2.7% | met |
| V4 | spheres: lines are radii within 5% of a spacing | 4.4% on the finest | met, with little to spare |
| | the cube's symmetries to 1e-8 of the radius | 8e-10 | met |
| V6 | every mesh in the plane as it was | 75 files, and 56 of private cases, the same | met |

**What to know:** beside a cube's corner the lines' error is of first order. It stays near 4.4% of a spacing on the finest level, however fine that is. See "At the cube's corners".

## What was run

```sh
bin/dev cmake --build build
bin/dev bash -c 'cd build/experiments && for n in 16 32 48; do ./exact_lines ellipsoids $n & ./exact_lines spheres $n & done; ./exact_lines ellipsoids 32 2 & ./exact_lines ellipsoids 32 8 & wait'  # data/lines.txt, 16 s
bin/dev bash -c 'mkdir -p out/3d && cd build/experiments && for s in ellipsoids spheres; do ./volumes $s 48 3 lines & ./volumes $s 64 3 lines /src/out/3d/$s-lines & done
                 ./volumes ellipsoids 64 3 straight /src/out/3d/ellipsoids-straight & wait'                    # data/volumes.txt, a minute; 380 MB of meshes, 12 GB of memory
bin/dev python3 experiments/3d-lines/plant.py                                                                 # the planted bugs
source etc/config_env.sh && python experiments/3d-lines/figures.py out/3d                                     # figures/
```

The bodies: ellipsoids with semi-axes 2, 1, 0.7 and, around it, 2.74, 2.12, 2 (confocal, t = 3.51); spheres of radii 1 and 2. The surface is a cube's six faces of n by n quads at equal angles. One rank each, several side by side, so times are
too long rather than too short.

## L1: the surface

It is there so that all that stands on it can trust it. `src/surface.h` has the shapes (sphere, ellipsoid), the builder, a split of each quad in four for a surface from a file, the neighbours, and the check: edges of one
quad or of three, quads that face opposite ways, pieces that face inward or touch at a node, flat and turned corners, doubled and unused nodes.

- Area and volume come to the shapes' own by orders 1.99 and 2.00.
- A coarser level's nodes are the first of the finer one's, so nesting is a matter of numbering and not of tolerance.
- A surface goes to a file and comes back to the bit, by the one reader and writer. A surface in space is not looked over by `mesh_check`, which takes QUAD4 for a mesh of the plane.

## L2: the shell and its field

Straight columns along the wall's normals to where they come out, and the field on them by multigrid. The direction is the gradient averaged over a node's elements; on the wall and on the outer surface, where the field is constant, it is the true
normal. The scratch study did that on the wall only.

First cell 1e-4 of each column, n layers. The direction is off at the shell's inner nodes, in degrees; the line where it ends:

| shape | n | nodes | direction, r.m.s. | direction, most | line's end, r.m.s. | line's end, most | the same, in spacings |
|:--|--:|--:|--:|--:|--:|--:|--:|
| ellipsoids | 16 | 26,146 | 0.131 | 0.580 | 4.71e-3 | 1.00e-2 | 0.048 |
| | 32 | 202,818 | 0.033 | 0.243 | 1.23e-3 | 3.65e-3 | 0.035 |
| | 48 | 677,474 | 0.015 | 0.155 | 5.78e-4 | 1.89e-3 | 0.027 |
| spheres | 16 | 26,146 | 0.057 | 0.477 | 1.68e-3 | 8.14e-3 | 0.0446 |
| | 32 | 202,818 | 0.017 | 0.216 | 5.13e-4 | 4.06e-3 | 0.0445 |
| | 48 | 677,474 | 0.008 | 0.137 | 2.47e-4 | 2.69e-3 | 0.0442 |

![Errors against n](figures/orders.png)

The ellipsoids' numbers are those of the scratch study or a little better, so what the plan marked [S] on lines is now measured here.

## L3: the lines

All columns march together, four steps from layer to layer of the shell, and each step ends at a quad's edge where it meets one.

- **The steps cost nothing.** With 2, 4 or 8 a layer the errors are the same in all five digits printed: what is left is the field's.
- **They end where they should.** On a direction that the shell carries exactly, the steps' own error falls by orders 3.91 and 4.00, with 240 crossings of edges. A step that ran past an edge would spoil that, and planted, it does.
- **A sideways velocity** can be given, one for each column and step; nothing uses it yet. It was tried on spheres, where it must wind each column into a known spiral, and it does, by first order in the steps, since it is held for each. Nothing given and
  nothing sideways are the same to the bit.

## L4: the volumes

Layers by arc length on the lines, by the plane's own spacing law. The first cell is 1e-4 of the shortest way between the bodies, the growth at most 1.2, both on the finest level.

Finest 64 quads along a face and 64 layers; "outside" is on the outer surface:

| columns | level | nodes | smallest scaled Jacobian | the wall's smallest corner | skew outside, most / r.m.s. | variation of areas, wall / outside | worst neighbours, wall / outside |
|:--|--:|--:|--:|--:|--:|--:|--:|
| ellipsoids, lines | 0 | 26,146 | 0.655 | 0.657 | 5.4 / 3.8 deg | 0.244 / 0.120 | 1.156 / 1.113 |
| | 1 | 202,818 | 0.641 | 0.641 | 2.8 / 1.9 | 0.245 / 0.120 | 1.083 / 1.060 |
| | 2 | 1,597,570 | 0.633 | 0.633 | 1.4 / 0.95 | 0.245 / 0.121 | 1.043 / 1.031 |
| ellipsoids, straight | 0 | 26,146 | 0.655 | 0.657 | 18.0 / 9.6 | 0.244 / 0.158 | 1.156 / 1.131 |
| | 1 | 202,818 | 0.641 | 0.641 | 15.9 / 8.9 | 0.245 / 0.160 | 1.083 / 1.065 |
| | 2 | 1,597,570 | 0.633 | 0.633 | 15.0 / 8.8 | 0.245 / 0.160 | 1.043 / 1.032 |
| spheres, lines | 0 | 26,146 | 0.864 | 0.867 | 5.1 / 3.8 | 0.088 / 0.088 | 1.083 / 1.083 |
| | 1 | 202,818 | 0.866 | 0.866 | 2.6 / 1.9 | 0.089 / 0.089 | 1.045 / 1.045 |
| | 2 | 1,597,570 | 0.866 | 0.866 | 1.3 / 0.94 | 0.090 / 0.090 | 1.024 / 1.059 |

![Two planes of symmetry, on lines and on straight columns](figures/sections.png)

- **On lines the skew halves with each level; on straight columns it stays.** What is left on lines is that a quad is flat.
- **The smallest Jacobian is the wall's own corner.** The plan inferred that; here the two are the same to 0.003 on every level. A better surface is the only way to a better one.
- **Lines spread the quads more evenly than the wall has them,** and more so than straight columns do.
- **Coarse levels grow fast.** 1.2 on the finest is 2.07 on the coarsest of three. For a family that is to be used, name the growth on a coarser level and take more layers.

![The outer surface's areas](figures/outer.png)

The 1.6 million nodes took 42 s to make on lines, field, march and layers, and 3.4 GB; the 677,474 took 17 s and 1.5 GB.

## At the cube's corners

![The lines' ends beside a cube's corner](figures/corner.png)

- **Where.** On the seams, a quad or so from the eight nodes that have three quads. There the plain average over a node's elements is off by the first order. Between spheres a line never leaves that place, so its end is off by the first order too: 0.045, 0.045 and
  0.044 of a spacing. Between ellipsoids most lines move across the seams, and the error falls faster.
- **What it does.** On the finest level between spheres the worst neighbours outside are 1.059, for 1.024 on the wall. That will not fall with refinement. The coarser levels are samples of the finest lines, so they have a half and a quarter of it in their own spacings.
- **It stays a matter of eight places.** An error of first order at a fixed number of nodes is of order 1.5 by r.m.s. along the seams, and of order 2 over the surface. Along the seams between spheres it is 1.47 and 1.51; over all lines 1.71
  and 1.80, rising. So V3's r.m.s. orders should hold on finer meshes. [the orders measured, the reason inferred]
- **What might mend it,** neither tried: an average weighted by the elements' shape at the node, or a shell with twice the quads of the finest level.

## The bend at the seams

Seen by the user in the pictures: the angle at which the mesh's lines meet between two patches goes all the way out. At a node of four quads two lines go straight on; the bend is the angle between a line's piece before the node and the one after. The larger of the
two at each node, in degrees, by `kinks.py` (`data/kinks.txt`, 3 s):

| columns | quads along a face | seams, wall: most / r.m.s. | seams, outside: most / r.m.s. | elsewhere, outside: r.m.s. |
|:--|--:|--:|--:|--:|
| spheres, lines | 16 | 53.3 / 33.4 | 53.3 / 33.4 | 0.01 |
| | 32 | 56.7 / 34.5 | 56.6 / 34.5 | 0.02 |
| ellipsoids, lines | 16 | 89.4 / 39.4 | 63.3 / 33.9 | 1.1 |
| | 32 | 93.7 / 40.7 | 67.2 / 35.0 | 0.54 |

- **It is the wall's own,** and the lines carry it out. That they do so nearly unchanged between spheres is right: exact lines would too. Between ellipsoids the outer surface is rounder, and the bend is less there.
- **It does not fall with refinement,** as a smooth line's bend does.
- Nothing in L1 to L4 is made to smooth it. That is the next step: `docs/SPRINT-3d.md`, decision 7.

```sh
source etc/config_env.sh && python experiments/3d-lines/kinks.py out/3d
```

## The tests, and bugs planted in them

22 tests: `test_surface`, `test_volume`, `test_march`, `test_grow`, each against geometry, exact fields, symmetry or a case worked out by hand. With them the suite has 119, all passing.

59 bugs were planted one at a time in copies of the source, by `plant.py` from `planted.txt`. All are caught. On the way:

- Two were missed at first, in L4: a refusal that named the wrong node, and skew taken by a quad's diagonal. Each led to a sharper test. The second took two tries: the first quad worked out by hand was so even that the wrong formula only changed the
  order of its angles.
- One was no bug: a closed surface's volume does not depend on where it is measured from. It was replaced.
- `plant.py` now refuses to run when a test fails with nothing planted, and when no bug is chosen. Both had passed for success once.

## Not done here

Planes of symmetry and open ends (L5), the biconic (L6), sliding (L7), any solver run. Bodies that are not convex are out of the sprint. The march and the layers run on one rank; the field can use several, which was not tried here.
