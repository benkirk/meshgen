# Sprint: 3D volumes grown from a surface along the field's lines

Status: **L1 to L4 are done (2026-12-31), and V1 to V4 and V6 are met: `experiments/3d-lines/REPORT.md`. The user has looked at the meshes (decision 7). Next: the bend at the seams.** This is stage C of `docs/PLAN.md`, begun early and planned again. The
sprint's text, bars, decisions and amendments live here only.

How to read the evidence: **[M]** measured in this repository, with its record. **[S]** measured once by a scratch program on 2026-12-31, not reviewed; step L2, L3 or L7
repeats it before anything rests on it. **[C]** read in code. **[I]** inferred.

## The done-state

1. **A closed surface of quads becomes a volume of HEX8 along the field's lines.** The input is the surface, its true shape, a first cell, a growth rate and an outer
   boundary. Three nested levels pass the fault check.
2. **The lines are tested against exact ones** that curve in all three directions, with orders.
3. **A sphere's quarter,** with two planes of symmetry and an open end, is laid beside an existing mesh of it.
4. **A body that is not a sphere** is meshed: a biconic, once its published source is named.
5. **Columns can slide** within the field's levels toward even spacing, under a cap on their tilt and a limit on the neighbour ratio, when the caller asks for it.

## The terms

| term | meaning |
|:--|:--|
| surface | the body as a mesh of quads in space, closed, or cut by planes of symmetry |
| true shape | what the surface's nodes lie on: a formula that puts any nearby point on it |
| shell | the throwaway mesh between the body and the outer surface: straight columns of HEX8 on which the field is solved |
| line | a gradient line of the field, from a node of the body to the outer surface |
| patch, seam | a closed surface of quads is made of patches, here a cube's six faces blown up; a seam is where two meet, and the quads' edges have a kink there |
| irregular vertex | a node where three quads meet, or five. A cube's surface has eight, of three |
| level | a surface on which the field has one value. A layer of the mesh need not be one |
| tilt, cap | the angle between a column and the field's line it crosses; the largest that is allowed |
| variation | of the quads' areas on a surface: the standard deviation over the mean |
| neighbour ratio | the larger of two touching quads' areas over the smaller; the worst on a surface is quoted |
| confocal ellipsoids | ellipsoids whose squared semi-axes differ by one number t. The field between two of them has exact lines |

## Decisions on record

The user's, 2026-12-31. Quotation marks hold the user's words.

1. **3D starts now, and with field lines.** "Yes I'd like to do this with field lines." Read here: before gate B and step B5 of the plan, which this sprint does not need; and
   volumes on straight columns are not a step of their own, only the shell and a comparison.
2. **Sliding comes soon, by an idea of the user's.** "Sliding will be important soon, I have an idea for that stand by". Followed by decision 3.
3. **Sliding is a smoothing held to the field's levels.** The user's idea: "constrained smoothing at layers (the 3D sliding analog)"; "Smoothing layers gradually to uniform lateral spacing will eventually be imlortant". Then
   "Yes please add it", to: the tracer marches all columns together from the start; sliding is off by default, with 10 degrees as the suggested cap; and the bars V7 to V9 below. The limit on the neighbour ratio, asked
   about at the same time, is decision 4.
4. **The neighbour ratio has a limit, an input of its own, and it may tighten from layer to layer.** "Yes we should limit neighbor ratio as its own input metric, input or  can relax layer to layer.  So layer N+1 could have a neighbor
   ratio that is say 0.98 that of layer N's (for example)". How that is read is under "The limit on the neighbour ratio".
5. **The bars V1 to V6 are agreed.** "I agree to the bars", to a question that named the steps L1 to L6 too. Read here: the steps as well. "Please prepare the sprint plan and a kickoff prompt for clean context".

6. **Later: the body's surface is smoothed too.** "We should eventually be able to smooth the initial surface itself so that the surface lines vary smoothly. I think it is the same technology". Read here: not a step of this sprint yet. How it may go is under
   "Smoothing the surface itself".

7. **The meshes are looked at, and the bend at the seams comes next.** "Yes these look great. I see the interface angle between patches carried all the way to the boundary. I'd like to see that smooth in the next steps". Read here: the gate of L4 is passed; and the
   smoothing within a surface, on the wall (decision 6) and on the levels (L7), comes before L5. Which of the two is first, and a bar for the bend, are open.

## What is known at the start

**Of the parts we have** [C, but where marked]:

- Serve 3D as they are: the solve on HEX8 with multigrid (2 million nodes in 39 s and 4.6 GB [M, `experiments/eikonal/REPORT.md`]), two gradients that need no columns, the
  spacing law, the Exodus reader and writer, the cells' and sides' fault check, the wall distance.
- Are of the plane: the outline, the pairing, the shell, the chart and its tracer, the numbering by columns, the grid's measures, the outer offset, the corner's laws, sliding.
- Sliding's rule uses the field's conjugate function. Space has no single one: a line there is where two such functions are constant. So today's rule does not carry over. [I]

**Lines in 3D** [S]. The field between an ellipsoid with semi-axes 2, 1 and 0.7 and the confocal one with t = 3.51, on six patches of n by n quads and n layers, the first cell
1e-4 of the gap. A line from the wall's point X is exactly x_i = X_i sqrt(1 + t / a_i^2). The columns, laid along the wall's normals, end up to 0.22 away from the lines' ends. The direction is off
at the shell's inner nodes, and the line where it ends; r.m.s. is the root mean square.

| n | nodes | gradient by | direction, r.m.s. | direction, most | line's end, r.m.s. | line's end, most | the same, in spacings |
|--:|--:|:--|--:|--:|--:|--:|--:|
| 16 | 26,146 | elements | 0.131 deg | 0.580 | 4.97e-3 | 1.05e-2 | 0.050 |
| 32 | 202,818 | elements | 0.033 | 0.243 | 1.27e-3 | 3.72e-3 | 0.036 |
| 48 | 677,474 | elements | 0.015 | 0.155 | 5.89e-4 | 1.93e-3 | 0.028 |
| 16 | 26,146 | least squares | 0.317 | 1.393 | 5.53e-3 | 2.21e-2 | 0.105 |
| 32 | 202,818 | least squares | 0.095 | 0.718 | 1.45e-3 | 1.04e-2 | 0.099 |
| 48 | 677,474 | least squares | 0.048 | 0.484 | 6.95e-4 | 6.65e-3 | 0.095 |

- **The typical error is of second order; the largest is not.** By elements the orders of the line's end are 1.97 and 1.90 for the r.m.s., 1.49 and 1.63 for the largest.
- **The seams are where least squares is worst,** and there it is first order. The average over elements is 3 times better in direction. It is the choice here.
- **A step of the tracer must end on the edge of a quad.** A first version stepped past it and folded the overshoot into the next quad: at n = 48 the largest error was 7.4e-3, not 1.9e-3.
- **Meshes laid on the lines had no faults** at any of the three sizes. Their layers' skew at the outer surface was 2.3 degrees at n = 48, against 15.3 on the straight columns. The smallest scaled
  Jacobian, 0.64, was the same on both, so it is likely the surface quads' own. [I]
- At n = 48 the solve took 8 s, the gradient 1 s and all 13,826 lines 2 s, on one rank, with other runs beside it. Memory was not measured.

**Sliding in 3D** [S]. The same ellipsoids, scratch programs, each case run once. Three wall spacings: the cube's own, a wavy one and a bunched one.

The rule: all columns march outward together, and at a height s each goes along t + V, where t = grad phi / |grad phi|, V is square to t, and |V| is at most tan(cap) times a ramp from 0 at the wall to 1 at `start`.

- V = limit[g d + (c / spacing) P D], with P = I - t t^T; g = 4 over the unit length, c = 1, `start` = 0.1 of it. None of these was tuned.
- d = grad(psi) / 2 + P (I + a K)^-1 a P(-K x) / 2, where lap(psi) = ln(mean area / area) on the level, K is the quads' stiffness with area weights, and a = (n/4)^2. The first half evens the areas; the second shapes the quads.
- D is the area-weighted mean pull of a node's neighbours. It stops folds that the long moves would leave.
- The move is made in the shell's own coordinates (quad, u, v, up), so a node stays on its sheet. Layers are then laid by arc length along the slid columns, so the first cell is as asked.

At the outer surface, n = 32:

| wall | cap | variation | areas, most over least | worst neighbour ratio | skew, r.m.s. | smallest scaled Jacobian |
|:--|--:|--:|--:|--:|--:|--:|
| the cube's own | 0 | 0.121 | 1.65 | 1.06 | 2.1 deg | 0.641 |
| the cube's own | 10 | 0.087 | 2.34 | 1.32 | 4.7 | 0.638 |
| wavy | 0 | 0.502 | 7.94 | 1.13 | 2.2 | 0.635 |
| wavy | 5 | 0.307 | 4.89 | 1.37 | 3.4 | 0.633 |
| wavy | 10 | 0.166 | 2.96 | 1.32 | 5.5 | 0.629 |
| wavy | 20 | 0.094 | 2.46 | 1.33 | 8.7 | 0.624 |
| bunched | 0 | 0.538 | 7.12 | 1.10 | 2.1 | 0.498 |
| bunched | 10 | 0.384 | 5.93 | 1.46 | 6.0 | 0.498 |

- **It evens the whole and roughens the neighbours.** The worst ratios sit at the irregular vertices, and on the bunched wall at seams too, and do not fall with refinement. On a wall that is even already, sliding makes the extremes worse.
- **Plain Laplacian smoothing fails here:** with equal weights the wavy wall's areas went from 7.94 to 15.6, most over least. The weights by area are what evens them.
- **It can fold.** Without D, 30 cells turned over at n = 32 (bunched, 10 degrees), and none at n = 16. With it, a case made harsh on purpose failed at a cap of 30 degrees at n = 32, and at 60 at n = 16. Nothing proves that
  columns can not cross, so every level is to be checked.
- **Layers need not be levels.** With first cells that vary 3 to 1 the layers slant from the levels by 3.8 degrees r.m.s. at most, a quarter of the way up; with one first cell it is 3.0, so most comes from the body's shape. The variation there is 0.417 on
  the layer and 0.420 on the level. So smoothing on the levels is enough for these shapes.
- At n = 48 (bunched, 10 degrees) there were no faults; the smoothing took about 10 s.

## The limit on the neighbour ratio

Decision 4, as read here. Nothing of it is built or tried. [I]

- **Two inputs:** `limit`, the ratio wanted, and `relax`, a factor of at most 1 from one layer to the next. What layer N + 1 may have is the larger of `limit` and `relax` times what layer N has. With `limit` alone, it holds from the
  first layer on which columns slide.
- **An example.** A wall whose worst ratio is 1.30, `limit` 1.10, `relax` 0.98: the layers above may have 1.274, 1.249, 1.224 and so on, and reach 1.10 at the ninth.
- **From what layer N has, not from what it was allowed.** So a layer that could not keep up does not leave a debt that the next must pay at once.
- **What gives way, proposed:** first, no quad turns over; then the cap on the tilt; then the ratio. Near the wall the layers are so thin that a column under the cap can hardly move sideways, so there the ratio falls more slowly than `relax` asks. The
  program says on how many layers, and where, the limit was not met. It does not stop for that.
- **Families.** As the plane's code does for first cells, both numbers belong to a named level. On a mesh twice as fine `relax` is its square root, since there are two layers for one, and so is `limit`, where the spacing is smooth. At an irregular vertex it is not
  smooth, and the ratio does not fall with refinement: what the limit means there is for the trial to say.
- **The likely way:** sliding evens the areas at a rate g. Where a pair is near the limit, the move that would widen it is held back and a local evening of that pair is added. The price is less even spacing over the whole; how much is not known.

## Smoothing the surface itself

Decision 6, as read here. Nothing of it is built or tried. [I]

- **The same rule.** The wall is the level where the field is 0. Sliding's V moves the nodes within it, with the true shape's normal for t, and after each move the shape puts a node back on itself (`Shape::onto`, L1). There is no march, so no cap on tilt; it goes on until
  the nodes rest. The limit on the neighbour ratio may serve here as well.
- **Levels stay nested,** if the finest surface is smoothed and the coarser ones are taken from it.
- **What it may bring.** The volumes' smallest scaled Jacobian is the wall's own corner [M], and the lines' error of first order sits where the seams bend sharply [M]: a smoother surface may help both.
- **What it can not do:** take away a node of three quads. The lines bend there however the nodes lie.
- **To be settled:** what is held (corners, edges, planes of symmetry, nodes that are placed on purpose), and a surface from a file with no formula for its shape.

**The bend at the seams** [M, `experiments/3d-lines/REPORT.md`]. Between spheres the mesh's lines bend by 34 degrees r.m.s. where they cross a seam, on the wall and on the outer surface alike, and refinement does not lessen it. The field's lines carry outward what the wall has. So
there are two ways, by one rule: smooth the wall, and there is less to carry; or slide, and it fades on the way out, but stays at the wall. No bar covers it: V7 to V9 are about folds, tilt and areas. [the two ways inferred, not tried]

## The bars

V1 to V9 are agreed (decisions 3 and 5). V10 is proposed, and is settled after the trial that opens L7.

On confocal ellipsoids and on concentric spheres, three meshes each, first cell 1e-4 of the gap.

- V1. No faults on any of three nested levels.
- V2. Nodes of the wall and of the outer surface are on their true shapes to 1e-12 of the body's size. A coarser level's nodes are the finer one's, to the bit.
- V3. On the ellipsoids: the direction and the line's end are of order 1.8 or more by r.m.s.; the line's end is of order 1.3 or more at its largest, and under 5% of a spacing on the finest.
- V4. On the spheres: the lines are radii within V3's 5%. And the mesh has the cube's own symmetries, to 1e-8 of the radius.
- V5. On a plane of symmetry the lines stay on it, exactly.
- V6. Every mesh in the plane is as it was: `experiments/baseline.sh` before and after, and `experiments/same.sh` on the two.
- V7. Sliding by 10 degrees on the wavy and the bunched wall: no faults at n = 32 and at n = 48.
- V8. No tilt is more than 1 degree over the cap.
- V9. On the wavy wall at 10 degrees and n = 32, the variation at the outer surface is at most half of what it is with no sliding.

- V10, proposed. On the wavy wall at 10 degrees, n = 32 and 48: no layer's worst neighbour ratio is over what the two inputs allow, but where the columns are at the cap; those layers are counted and named. V7 and V8 still hold. Whether V9 does is part of the trial.

With sliding off, the mesh is the one without it, to the bit.

Findings, with no bar: skew, crowding, the smallest scaled Jacobian and the evenness of the layers, each beside the straight columns'; time and memory against nodes.

## The steps

One commit a step, when the user asks for it.

- **L1. The surface.** Quads in space with their neighbours, and a check that they close, face outward and meet two at an edge. True shapes: sphere, ellipsoid. A builder: the cube's
  six faces blown up. A surface can be read from a file by the one reader. A bug is planted for each check.
- **L2. The shell and its field.** Columns along the wall's normals to the outer surface, HEX8 with side sets, the solve, the gradient by elements. V3's part on direction.
- **L3. The lines.** The tracer from quad to quad, each step ending at a layer or an edge. All columns march together, and a step takes a sideways velocity, which is nothing until L7. A line keeps its points, directions, field, arc length and
  place in the shell (quad, u, v, up). V3's part on lines.
- **L4. The volume.** The spacing law on the lines, three nested levels, the measures, the fault check. V1, V2, V4 and V6, with pictures. **Gate: the user looks at the meshes.**
- **L5. Planes of symmetry and an open end.** The sphere's quarter: V5; the body carried on past its end and closed, those columns thrown away, as in the plane. Beside the existing mesh of it: a
  diagnostic, each difference explained.
- **L6. The biconic.** A surface of revolution from its published dimensions: a nose patch and rings, with nodes on the true shape. Where its two cones meet, a convex edge, the column is laid by rule along the bisector.
- **L7. Sliding** by the rule above, off unless asked for, with a check for turned-over quads on every level. V7 to V9, at n = 32 and finer, since n = 16 hid a failure. It needs L4 only, so it may come before L5. How it meets a plane of symmetry
  and an edge is not known yet. It opens with a scratch trial of the limit on the neighbour ratio, `limit` at 1.1, 1.2 and 1.3 and `relax` at 1, 0.98 and 0.95, which says what the limit costs in evenness. The user then settles V10. The trial needs none of L1 to L6.

The experiments and their record go to `experiments/3d-lines/`.

## Not in scope

Making a surface mesh from CAD; compression corners in 3D, and so the stacked ellipses; layers fitted to a shock; bodies on which straight columns fold; the companion solver's runs, until the user
asks; any change to that solver.

## Risks

- **A shell of straight columns folds** on a body that is not convex. Both shapes here are convex. The stacked ellipses are not.
- **Finer levels need new wall nodes.** On the cube's patches a formula gives them. For a surface read from a file, splitting each quad and putting the new nodes on the true shape may leave the spacing uneven at the old edges.
- **An uneven surface shows through** every layer above it, and the companion solver is sensitive to that (the plan, "What the solver asks of a mesh"). No bar covers it until a flow is run.
- **The largest error stays at the seams.** It falls more slowly than the rest, and V3 allows for that.
- **Sliding's jumps between neighbours may cost the flow.** The companion solver has shown a pressure deficit at an irregular vertex, and cell size jumps are one suspect (the plan, "What the solver asks of a mesh"). Only a flow run tells.
- **Sliding is untried** on planes of symmetry, sharp edges and bodies that are not convex.

## Open, for the user

1. V10, and which gives way first, after the trial.
2. The biconic's published source, and the word that its dimensions may stand here. L6 waits for both.
3. Whether smoothing the surface itself (decision 6) becomes a step here, before or after L7, and its bars.
4. Whether the lines' first-order error beside a cube's corners is to be mended, or left within V4.
5. A bar for the bend at the seams (decision 7), and which comes first, the wall or the levels. To be settled after a scratch trial of both.

## What goes into other tracked files

- `docs/PLAN.md`: its status, stage C pointing here, and an amendment. Done 2026-12-31.
- `README.md`, at L4: what the generator does in 3D.

## Amendments

- 2026-12-31. First written, with the scratch measurement of lines.
- 2026-12-31. Sliding is added, with its rule, its scratch measurements and V7 to V9 (decision 3); L3 marches all columns together.
- 2026-12-31. The bars and steps are agreed, and the neighbour ratio gets a limit that may tighten from layer to layer (decisions 4 and 5). V10 is proposed; a trial opens L7.
- 2026-12-31. L1 to L4 are done and their bars met. On the outer surface too the direction is now the true normal, which the scratch study did not do. New: smoothing of the surface itself, as an aim (decision 6).
- 2026-12-31. The gate of L4 is passed. The bend at the seams is measured, and smoothing it comes before L5 (decision 7).
