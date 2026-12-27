# A1: exact fields

What a field-line mesh costs and how well it can be computed, measured where the answer is known. This step redoes
the numbers the plan (`docs/PLAN.md`) marks **[S]** that need no private mesh, and adds the tests the plan asks of
step A1. 2026-12-26.

**To repeat it:** `source etc/config_env.sh`, then `experiments/a1-exact-fields/run_all.sh` (under a minute). It
runs every script, writes the tables to `data/` and draws `figures/`. Each result below names its script and table.

**Terms.** `R` is the wall circle's radius. `ds` is the wall spacing, `h` the height above the wall. *Off square* is
the angle between a layer and the perpendicular to a column. *Order* is the power of the mesh size with which an error
falls, seen between successive meshes. Everything here is measured by the scripts unless marked [I], inferred.

## What it says

1. **The split field is not a corner rule.** With the match 1, 3 or 10 wall spacings up, the layer at a 30 degree
   compression corner is as far off square, and the lines as crowded, as with one field, to 0.1 degree. The plan's
   candidate for bounding the corner fails.
2. **The corner law holds,** to `h/ds` = 10000: 60.7 degrees off square, the next line 0.13 `ds` away, both still
   getting worse.
3. **Leaving the field does bound the corner.** Straight columns above the match hold it at 16 to 24 degrees. The price
   is a kink in the columns at the match, 7.5 degrees for a match at 1 `ds`.
4. **Two scouting results were faults of the scouting's tracer.** Traced lines converge at second order, not first.
   The angle at the axis falls eight times a doubling and does not stall.
5. **A triangulation serves, and quadratic elements make it much better.** With linear elements and a fitted gradient,
   lines end within 3.5e-5 R at 50 nodes a radius. Quadratic elements with curved boundary edges are 18 and 48 times
   closer at the same number of unknowns; with straight edges they gain nothing.
6. **A wall graded into the corner makes the crowding worse.** The field carries the grading outward: 100 to 1 on the
   wall is about 500 to 1 at 100 far spacings up a 30 degree compression corner.
7. **Sliding the columns along the field's levels cures it, with one knob: the largest tilt.** At 20 degrees that 500
   to 1 is under 2 to 1 at the same height, no cell turns over, and the wall's spacing is untouched.

## The scouting numbers

| the plan's number | here | verdict | table |
|:--|:--|:--|:--|
| bilinear elements: direction off by 0.000 degrees near the wall, 0.02 at the outer layers | 0.00003 below 0.01 `ds`, 0.024 above 1 `ds`, 48 columns; order 2.0 | confirmed | `fem_direction` |
| line ends off by 0.003 to 0.004 of a spacing at four resolutions: first order in R | 0.0054, 0.0026, 0.0013, 0.0006 of a spacing; order 2.04 in R | **corrected** | `fem_line_ends` |
| separate solves do not nest: 8e-4, 3e-4, 9e-5 R | 5.3e-4, 1.3e-4, 3.1e-5 R; order 2.04 | conclusion stands, numbers **corrected** | `nesting` |
| constant panels: 4.1 degrees at 1e-4 of a panel with 32 on the half circle, 1.1 with 128 | 4.10, 1.13; order 0.9 to 1.0 there | confirmed | `panels_direction` |
| linear panels: second order with the exact density; a solve is A1's | exact density: order 1.9 to 2.0. Solved: 0.00002 degrees at 1e-4 of a panel and 0.001 at one panel with 128; order 1.9 or better | confirmed, and the solve does better | `panels_direction` |
| 25 degree tip: first column 8.3, 9.0, 9.4 degrees off, not converging | 8.33, 8.98, 9.42 | confirmed | `fem_corner` |
| equal arc length: skew 5.7 degrees; equal fraction: 0.67 | 5.65, 0.67 | confirmed | `skew_by_law` |
| corner law: 35 degrees and 0.33 at `h/ds` = 100, 48 and 0.21 at 1000; `I` = 0.236 | 35.4, 0.332, 48.4, 0.209; `I` = 0.2356 | confirmed | `corner_law`, `corner_growth` |
| tangent of the skew up 15% a level, lines 13% closer | 14.9%, 12.9% | confirmed | `corner_growth` |
| 55 degree shoulder: 27 degrees at the wall, 9 at 100, lines 3.8 `ds` apart | 27.4, 9.1, 3.83 | confirmed | `corner_law` |
| the fraction law does not change the growth | tangent grows as height to the 0.200; the arc-length law's power is 0.2 | confirmed | `corner_fraction_law` |
| the wall's expansion `(s'/s) h - (k'/2) h^2` | error falls at order 2.97 with both terms, 1.97 with the first alone | confirmed | `wall_expansion` |
| a straight start misplaces a node by under 1% at 360 panels a circle, 2.5% at 90 | 0.62%, 2.47% | confirmed | `straight_start` |
| exit column: 5 degrees at 0.25 R (far surface 0.5 R off); at 1 R, 14 (2 R off), 21 (5 R), 27 (20 R); none without an extension | 4.6; 14.1, 21.4, 27.4; 0 to round-off | confirmed | `closure_lean` |
| past five radii the extension's length moves the lean by half a degree | 0.5 degrees with the far surface within 5 R; **3.5 with it 20 R off** | holds only for a near far surface | `closure_lean` |
| angle at the axis: nose 0.012 and 0.009 degrees at 48 and 96 columns; rear 0.08 and 0.05 | nose 0.0121 and 0.0015; rear 0.024 and 0.0030 | **corrected** | `axis_angle` |

Not redone here: the ends of field lines on three existing meshes, which are private (step A2). Not redone at all:
panels on a no-flux side and the scale at which a logarithmic kernel degenerates. The plan cites neither, and the
panels here are set up so that neither arises.

**Why the tracer mattered.** The scouting marched in index space with a four-stage step whose last stage fell in the
next cell, taller by the growth ratio. That is an error of the first order in the ratio less one. `fem_circles.py`
keeps that tracer beside the corrected one: 8.1e-5 R against 1.0e-5 at 192 columns.

**The axis rule's margin** follows. What is left at the axis is the rule's own parabola on a curved layer: exact
lines, traced lines and straight columns give the same angle at the nose to all printed digits. It is 0.098 degrees at 24 columns
on the half circle, 0.012 at 48 and 0.0015 at 96, against the solver's 0.1. The risk the plan lists is one of coarse
meshes, not of the field.

![Orders of the traced lines](figures/orders.png)

## The corner

![The corner law](figures/corner_law.png)

The formula is within 1% of the exact angle from `h/ds` = 10 up (3% at the convex corner). Far below
`h/ds` = 1 the angle is half the wall's own turn.

**The split field.** Inner field: the corner's own, followed to its level that crosses the corner's column at the
match. Outer field: 0 on that level, 1 on a far surface, by bilinear elements. The far surface here is the walls
moved out by 1000 `ds`; a level of the corner's field, and distances of 100 `ds`, give the same picture
(`split_corner`).

| off square (degrees) / next line (`ds`) at `h/ds` = | 3 | 10 | 30 | 100 | 300 |
|:--|:--|:--|:--|:--|:--|
| one field | 19.8 / 0.66 | 24.3 / 0.52 | 29.2 / 0.42 | 35.5 / 0.33 | 42.0 / 0.26 |
| split, match at 1 | 19.8 / 0.66 | 24.3 / 0.52 | 29.2 / 0.42 | 35.5 / 0.33 | 42.0 / 0.26 |
| split, match at 3 | 19.8 / 0.66 | 24.3 / 0.52 | 29.3 / 0.42 | 35.5 / 0.33 | 41.9 / 0.26 |
| split, match at 10 | 19.8 / 0.66 | 24.3 / 0.52 | 29.2 / 0.42 | 35.5 / 0.33 | 41.9 / 0.26 |
| straight above a match at 1 | 16.7 / 0.81 | 16.7 / 0.81 | 16.6 / 0.82 | 16.4 / 0.83 | 15.9 / 0.86 |
| straight above a match at 3 | 19.6 / 0.67 | 19.5 / 0.67 | 19.4 / 0.68 | 18.9 / 0.70 | 17.5 / 0.75 |
| straight above a match at 10 | 19.8 / 0.66 | 24.2 / 0.53 | 23.8 / 0.53 | 22.7 / 0.56 | 19.9 / 0.65 |

![The split field and straight columns at the corner](figures/split_corner.png)

**Why it cannot work.** [I] A field that is 0 on a level of the corner's field and grows away from it is that same
field less a constant, unless the far surface says otherwise. Rounding the corner at the match changes nothing above
it, because the level is already a surface of the field. Another inner field would not help: seen from well above the
match, the outer field's inner surface is a corner of the same angle, and the same power of height returns.

**Straight columns above the match** bound both measures because they leave the field. Two costs. The direction jumps
at the match: 7.5 degrees for a match at 1 `ds`, 2.5 at 3 and 0.6 at 10, at the first column. And a match stated in
wall spacings moves with the level, so nested levels need one match for the family, set in length: a match 3 spacings
up on the coarsest of four levels is 24 up on the finest, where the lines are already at 28 degrees and 0.44. [I, from
the law]

![Meshes at the corner](figures/corner_meshes.png)

**What the levels offer another rule.** The user, 2026-12-26: "I have ideas for the corner. Tangential smoothing confined to the
isosurface. To be discussed when we get there". For that discussion, `corner_levels` records what layers laid on
levels of the field have at the 30 degree corner. Columns meet them square, so skew is zero before any smoothing and
crowding is what is left: 0.53 `ds` at `h/ds` = 10, 0.33 at 100, 0.21 at 1000. Heights are uneven near the wall: where
the corner's node is 0.01 `ds` up, its neighbour is at a third of that and the twelfth node at a fifth. At 30 `ds` up
they are at 0.99 and 0.91. So levels can carry the layers some spacings up, and cannot give even first cells.

**A wall graded into the corner** (`corner_graded`). The user, the same day: "my smoothing would matter more on a
practical mesh that grades into the corner on the surface". It would. The law's `ds` is the spacing at the corner, so
grading moves the corner's column up the curve: with the corner's spacing a hundredth of the far one, a point 100 far
spacings up is at `h/ds` = 10000. Growth of 1.1 a node; gaps between lines measured along the field's level through
that point, in far spacings:

| 30 degree compression, far spacing over the corner's | height (far spacings) | off square (degrees) | gap at the corner | gap past the graded part | ratio |
|--:|--:|--:|--:|--:|--:|
| 1 | 100 | 35.4 | 0.33 | 0.43 | 1.3 |
| 10 | 100 | 48.4 | 0.021 | 0.65 | 31 |
| 100 | 1 | 35.4 | 0.0033 | 1.00 | 301 |
| 100 | 100 | 60.7 | 0.0013 | 0.66 | 496 |

At a 55 degree convex corner the same 100 to 1 falls to 15 to 1 at that height. So on a graded wall a smoothing along
the levels has two things to undo, the corner's crowding and the wall's own grading, and the second is the larger.

**Sliding along the levels** (`slide_corner.py`, `meshgen.slide`). The user, the same day, on a sketch of three
strengths of sliding: "We'd need to use some metric to control 'too soon' and too hard. My vision is the center, gentle
sliding with some parameter or tuned knob."

The metric is the **tilt**: the angle between a column and the field line it crosses. In the field's own coordinates,
`phi` up the lines and `psi` along the levels, angles are kept, so the tilt is `atan(d psi / d phi)` exactly, for any
planar shape. The rule moves every column toward even spacing on its level at one shared relative rate, the fastest
that keeps every tilt under the cap. A shared rate cannot make columns cross. Three controls:

- **largest tilt**, for "too hard": the knob;
- **start**, for "too soon": the distance from the wall over which the tilt is let in, from zero at the wall;
- **stop ratio**: the widest gap over the narrowest on a level at which sliding ends.

Wall graded 100 to 1, one side 40 far spacings long, start 1, stop ratio 1.5. "Evened to 3" is the height, in far
spacings, above which the widest gap stays under three times the narrowest:

| largest tilt (degrees) | 30 degree corner: ratio at height 10 | at 100 | evened to 3 | cell's corner off square | 70 degrees between walls: evened to 3 |
|--:|--:|--:|--:|--:|--:|
| 0 | 476 | 622 | never | 15 | never |
| 5 | 52 | 3.2 | 107 | 15 | 79 |
| 10 | 27 | 2.1 | 59 | 15 | 59 |
| 20 | 13 | 1.7 | 32 | 21 | 45 |
| 30 | 7.6 | 1.7 | 22 | 31 | 37 |
| 45 | 4.0 | 1.6 | 14 | 45 | 30 |

![Sliding at two corners](figures/slide_corner.png)

- The cap is met exactly in every case, and no cell turned over in any of the 32.
- At the 30 degree corner the cells at the wall are 15 degrees off square whatever is done, so a tilt up to about 15
  costs nothing in the worst cell. [I, from the table]
- **The start matters little** beyond its own height: 0.1 to 10 far spacings moves "evened to 3" from 32 to 35.
- A longer side needs more height, 21, 32 and 43 for sides of 20, 40 and 80: there is further to slide.
- A first version stopped sliding abruptly and left a bend of 19 degrees. Slowing down from four times the stop ratio
  leaves 5.5 at the 30 degree corner and 14 at the sharp one. A wider band gains little and takes more height.
- **Meshes slid separately do not nest** (`slide_nesting`). Shared columns move by 0.20, 0.10 and 0.05 far spacings as
  the count doubles from 16 to 128, first order. Slide the finest mesh once and take every second column for the next.
- At the sharp corner nothing helps below about 3 far spacings; the field itself reaches there only weakly.

Not tested: a field solved for rather than exact, a body of revolution, where the levels and lines are still square but
`phi` and `psi` no longer scale alike, and a corner whose two sides have different spacing.

**Elements at a corner** (`fem_corner`). The direction error at the first column does not fall with the mesh: 8.3 to
9.4 degrees at a 25 degree tip, 0.64 at a 30 degree compression corner. The singular field looks the same at every
scale, so the error belongs to the column's number and not to its place. At a fixed place it falls: at 5 of 48 wall lengths from
the tip, 0.48, 0.27, 0.15 degrees. At a 90 degree compression corner the first lines run into the bisector: they are
off by 0.6 to 2.3 of the distances between them, which at the top are a fiftieth of `ds`.

## The split field on a smooth wall

`split_circles.py`: linear panels below the match, bilinear elements above.

- **Joined on one of the single field's own levels, it leaves no mark.** Line ends are off by 5.4e-4 to 8.5e-6 R from 24 to
  192 columns, order 2.00. The direction jumps by 0.025 to 0.0004 degrees, order 2.00: the numerics' error, not the
  method's.
- **With a free body's field inside, the bend jumps and the direction does not.** With the match at 1.05 R the
  measured jump in a line's curvature is 0.880 per R, the exact value 0.880; the direction jump is round-off. The
  single field's lines bend by up to 0.71 per R at the wall, so the jump is of the size of the bend itself.
- **What a mesh sees** (`split_mark`): an extra turn of the column at the match of 0.11, 0.33 and 0.95 degrees for a
  match at 1.02, 1.05 and 1.1 R, with cells growing by 1.15 a layer. Lines end 0.08, 0.20 and 0.40 of a spacing from
  the single field's, at 96 columns.

So the split does what the plan wants of it in the shock loop, and is no help at a corner.

## The field on a triangulation

`triangles.py`: linear elements on a shaken lattice, triangulated by Delaunay, three shakes, the worst of them given.

| edge (R) | nodes | fitted: wall, degrees | inside, rms | line ends (R) | averaged: wall, degrees | line ends (R) |
|--:|--:|--:|--:|--:|--:|--:|
| 0.04 | 2476 | 0.125 | 0.011 | 1.8e-4 | 1.24 | 1.3e-3 |
| 0.02 | 9623 | 0.038 | 0.0029 | 3.5e-5 | 0.70 | 4.5e-4 |
| 0.01 | 38049 | 0.013 | 0.0012 | 1.0e-5 | 0.36 | 1.6e-4 |
| 0.005 | 151315 | 0.0045 | 0.0005 | 3.5e-6 | 0.19 | 5.2e-5 |

- The gradient from a quadratic fitted to a node's neighbours gives the wall's direction at order 1.5 to 1.7 and the
  line ends at 1.6 to 2.3. The area-weighted average is first order at the wall. Use the fit.
- **Short of second order, and only partly explained.** The largest error inside falls at order 0.3 in the last
  halving. That is one node beside a circle in one of the three shakes; more than two edges in from the circles the
  largest error falls steadily, 0.042, 0.019, 0.011 and 0.005 degrees, about first order. Of the 20 worst nodes, 12
  to 20 lie within two edges of a circle, where the lattice meets the curve (`triangles_worst`). Without the shaking
  the orders are a little higher (1.6 to 1.8 at the wall) and still under two, so the shaking is not the main cause.

**Quadratic elements** (`triangles_quadratic.py`; the user, the same day: "My triangle mesh could also use P2 FEM if
that helps"). The same triangulations, with a middle node on every edge. The gradient is a cubic fitted to a node's
neighbours, and a line is traced through the gradient's own quadratic in each triangle.

| unknowns, about | linear: wall, degrees | quadratic: wall, degrees | linear: line ends (R) | quadratic: line ends (R) |
|--:|--:|--:|--:|--:|
| 9500 | 0.038 | 0.011 | 3.5e-5 | 7.8e-6 |
| 38000 | 0.013 | 0.0014 | 1.0e-5 | 5.5e-7 |
| 151000 | 0.0045 | 0.00023 | 3.5e-6 | 7.3e-8 |

- Orders: 2.6 to 3.0 for the direction at the wall, 2.9 to 4.4 for the line ends, 2.8 to 3.2 for the potential, where
  theory has 3 for the last.
- **The boundary's edges must be curved.** With the middle nodes left on the chords the line ends are off by 6.7e-5,
  1.9e-5 and 4.8e-6 R at those sizes, no better than linear elements. So the generator has to know the wall between
  its nodes: a curve through them, not the polyline.
- **The fit is worth having here too.** The plain mean of the triangles' gradients gives second order, 0.0029 degrees
  at the wall and 1.9e-6 R at the finest size.
- It should not help at a corner, where the field itself is singular. [I]

## The check that needs no exact answer

A second solve for the conjugate function, which is constant along a true line, gives an error of 2.1e-3, 5.2e-4,
1.3e-4 and 3.2e-5 R for lines whose true error is 7.0e-4, 1.7e-4, 4.2e-5 and 1.0e-5 (`conjugate_check`). It has the
same order and reads three times high, because it carries its own solve's error. It is safe to use where nothing
exact is known.

Two different throwaway meshes give lines that end 7.4e-4, 1.8e-4 and 4.3e-5 R apart (`two_throwaway_meshes`), order
2.05: the field, not the mesh it was solved on, decides the lines.

## The exit column

![The exit column's lean](figures/closure_lean.png)

Linear panels; halving the panel moves the lean by 0.03 degrees or less (`closure_lean_refined`). The lean rises to a
peak and falls again, because a line must meet the far surface square. The peak is 4.7, 14, 25 and 36 degrees for a far
surface 0.5, 2, 5 and 20 R off with an extension of 5 R.

## What this changes in the plan

Proposed, not applied; the plan is the user's.

- The risk "Compression corners get worse with refinement" loses its candidate rule. Another is needed before a
  finest-level double cone or double ogive can be judged.
- "First order in the nose radius" becomes second order; the nesting numbers and the axis numbers change; the axis
  margin does shrink at the expected rate.
- The throwaway mesh the plan names for later, a triangulation, wants quadratic elements and a curved wall.
- The rule at a corner: slide along the levels under a tilt cap, on the finest mesh of a family.
- "Past five radii the extension's length moves the lean by half a degree" needs "with the far surface within five".

## Limits

One smooth shape and one corner family, all planar. The corner is a wedge with straight walls, evenly spaced but for
the table with a graded wall and the sliding tables, which are graded too. The sliding here is on exact fields; sliding
on a field that is solved for came later and is tested in `test/py/test_fields.py`. Nothing here says whether a flow
solver minds the skew, the crowding or a kink: that is step A3.
