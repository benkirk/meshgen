# The hollow cylinder-flare with a filleted leading edge: what the generator needed for it

A cylinder 101.7 mm long, a 30 degree flare to x = 219.99 mm, a 10 degree bevel inside, and a fillet of 0.05 or 0.1 mm where the leading edge
is sharp on the model. 2026-12-28. Steps F1 to F4 of the plan, and the job that makes the meshes. **No flow solution has been run on them.**
The bars are decision 26.

**To repeat it:** build as the README says, then

```sh
bin/dev build/test/cxx/flare experiments/flare/made-up.case - 10     # data/made-up.txt, 13 s; a directory in place of - writes the meshes
bin/dev build/test/cxx/test_generator "a fine nose" "a fillet" "wall sizes" "facing the stream" "a shock over a corner"
```

A case is a file: the stream, the front, the first cells, where the flow separates and reattaches, the solver's side numbers. The one here is made
up, for Mach 7; no flow was computed for it.

## What was missing, and what was done

| missing | now |
|:--|:--|
| a wall whose two ends are not mirror images could not be closed | `close_body` lengthens one extension until one circle touches both. The plan had an extension for each end; this needs no new argument |
| a nose far smaller than the body: cells of the field's own mesh turned over | the pairing and the field's columns are finer about it, and coarser away from it |
| spacings along the wall only at corners and a tip | `WallSize`, at any place. A whole number of cells is then reached by a smaller largest one: stretching each side of a corner by itself made neighbours there differ by 1.13 where 1.10 was asked |
| nothing measured which way the outer boundary faces | `facing`: the least tilt of its sides against a stream. The job refuses less than 6 degrees or the Mach angle |
| a shock's fine cells close over a rounded corner: not tried | tried; nothing had to change |
| the field on a line below its first point off the wall swung about, and could be negative; sliding from very near the wall stopped there | a parabola through points farther apart |

## Measured

**A fine nose, against an exact field.** An ellipse of half axes 1 and 0.01, whose nose has a radius of 1e-4, inside a confocal one 0.045 ahead of it.

| field columns asked for, growth | nodes off, largest | 0.01 or more from the ends |
|:--|--:|--:|
| 96, 1.10 | 1.5e-5 | 9.5e-7 |
| 192, 1.05 | 1.1e-5 | 6.7e-8 |

Away from the nose the order is 3.8. **Within a radius or so of the nose it is about 1.3 over three refinements and uneven; why is not known.** It is
not how finely the pairing is sampled, nor the spline that draws the ellipse, nor the tracer's tolerance: each was varied and changed nothing. The number of columns alone does
not bring it down, the growth has to be refined with it. 1.1e-5 over the gap turns a line by about 0.01 degree.

**The fillet,** 0.05 mm: its lines are within 1e-4, of their height or the radius, of those of a field twice as fine.

**A shock 0.22 above a 30 degree corner:** the layers' sharpest turn over the corner is 11.8, 6.8 and 3.8 degrees on three levels (40, 45 and 50 not
rounded), and the cells at the shock are as asked.

**The made-up case,** columns slid by up to 10 degrees (`data/made-up.txt`):

| level | cells | faults | least scaled Jacobian | skew | growth up | along the wall | round the fillet | their length over height | boundary faces the stream by | kink over the corner |
|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 0 | 388 x 110 | 0 | 0.931 | 18.9 | 1.144 | 1.100 | 24 | 6.2 | 13.7 | 13.1 |
| 1 | 776 x 220 | 0 | 0.936 | 19.4 | 1.070 | 1.049 | 48 | 6.4 | 13.7 | 7.2 |
| 2 | 1552 x 440 | 0 | 0.938 | 19.6 | 1.034 | 1.024 | 96 | 6.5 | 13.7 | 3.6 |

**Earlier meshes:** the double cone's nodes move by 2e-9 at most, and the stacked ellipses and the HEG cylinder print as before but for one last digit. The exit column's lean on
B2's half cylinder moves by up to 0.02 degree, within its bar of 0.2.

**Planted bugs:** eleven, in the closing, the pairing, the field's columns, the wall's spacings, the facing, the rounding, the shock's size and the first step. All are caught. One was
not at first: the shock's cells were asked for hardly finer than the column's own, so a size half as large again passed. The test now asks for finer ones.

## Not done

Bars 7 and 8, the exits and the rounds, need the solver. The first cells await a table for this fillet.
