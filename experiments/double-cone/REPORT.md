# The double cone, 25 then 55 degrees: a sharp tip two ways, and a round nose

Configurations C and D of Knight and Mortazavi, "Simulation of Non-equilibrium Hypersonic Shock Wave Boundary Layer Interactions Using the Navier-Stokes Equations", CCD Report 2018-1, Rutgers, figures 9 and 10. 2026-12-29. Steps D1 and D2
of the plan, decision 28. **No flow solution is reported here.**

By the drawings' dimensions D is C with 8.68 mm cut from its tip, to about 0.02 mm, so x is from the sharp tip for both and one lies on the other.

**To repeat it:** build as the README says, then, for `block`, `point` and `round`,

```sh
bin/dev build/experiments/double_cone experiments/double-cone/made-up-block.case - 10    # data/made-up-block.txt, 12 s; a directory in place of - writes the meshes
bin/dev build/test/cxx/test_generator "an inflow plane"
bin/dev build/test/cxx/test_lines "a body and its mirror image"
```

## The three tips

- **Behind an inflow block.** The wall begins with 1 mm of the axis ahead of the tip. The first column is an inflow plane at constant x, the axis a side set of its own, and
  the tip a bend of 25 degrees in the mesh's floor.
- **Bare.** The first column runs up the axis from the tip. The cell between it and the cone has the cone's 25 degrees on every level. It is meant to stress a solver. It takes
  the nodes on the cone from 1 mm behind the tip on, and the outer line, that the block's mesh has. Its own cells at the tip are flat, so that it stays the harder case.
- **Round,** radius 6.35 mm, the layers wrapped about the nose and square to the axis.

## How the inflow plane is made

The body is closed with its own mirror image about the plane, so the plane is a line of the field by symmetry and nothing is imposed on the columns behind it. As traced,
the first column is within 9e-12 of its plane, on a body of length 2. The same mesh made another way, from the right half alone on its side with the plane as the line of
symmetry, differs by 2.1e-4 and 4.7e-5 with the field's mesh twice as coarse and as it is. That way fails for a short block, where the tip's normal crosses the plane
below the outer boundary; the mirror image does not.

## Measured, on made-up fronts at Mach 9 (`data/`)

| tip | cells on level 0 | faults, three levels | least scaled Jacobian | least angle within 0.1 mm of the tip, levels 0, 1, 2 | boundary faces the stream by |
|:--|--:|--:|--:|--:|--:|
| block | 515 x 110, 152 ahead of the tip | 0 | 0.887 | 76.2, 75.2, 74.1 | 19.0 |
| bare | 351 x 110 | 0 | 0.423 | 25.0 on each | 30.4 |
| round | 305 x 110 | 0 | 0.887 | 87.6, 88.8, 89.4 | 27.5 |

0.887 is the cosine of 27.5 degrees: the shoulder turns by 55, and a cell on either side has half of it. The layers' kink over the compression corner is 9, 4.7 and 2.2 degrees.

**The two sharp meshes differ off the wall too,** though their nodes on it are the same: one body is closed by a half circle on the axis and the other by its mirror image, and the
columns lean a little differently for it, more toward the exit.

## Straight columns on the round nose, to compare (decision 29)

`double_cone CASE - straight` puts straight columns in place of the field's lines: the same nodes on the wall, first cells, number of layers and outer curve. The ends, the corner and the
shoulder are matched with the outer curve by the line that halves their angle, and equal parts of the arc length are taken between. No faults (`data/made-up-round-straight.txt`). Level 0, on the made-up front:

| column's foot, x | columns apart at the front: field, straight | column to layer there: field, straight |
|--:|--:|--:|
| 92.08, the corner | 0.27, 0.51 | 91, 94 degrees |
| 100.09 | 1.06, 1.11 | 91, 77 |
| 110.15 | 0.59, 0.60 | 92, 62 |
| 130.03 | 1.16, 1.19 | 94, 58 |

The least scaled Jacobian is 0.887 for the field and 0.474 for the straight columns, which lean by up to 30 degrees all along the rear cone. That lean comes from the way they are paired at the corner and the
shoulder; another pairing would lean less there and more elsewhere. The two exits differ too: the last straight column stands upright, the field's leans forward by 32 degrees. **This is geometry only;** what it does to
the place where the shocks cross is for the solver.

**Planted bugs:** four, in the mirrored curve, the body's depth, the axis's side set and the plane. All are caught.

## Spacings at the tip and the shoulder

Two keys of a case, both used in the made-up ones. `shoulder` is the spacing along the wall at the shoulder on level 0, to both sides, growing away by 1.10 a cell. `square` is for the tip behind a block:
cells about as long as they are high along the axis and just behind the tip. In the made-up case they are 5 long and 5 high at the tip, in um, 6.8 and 6 at the inflow plane.

**The heights have to stay nearly even there.** With first cells of 2.5 um at the tip, rising to 6.5 within about 0.05 mm of axis (`made-up-block-uneven.case`), the layers above them shear: the least angle within 0.1 mm of
the tip is 34 degrees, against 76 with 5 rising to 6 over the whole millimetre, and the least scaled Jacobian 0.533 against 0.887. First cells that rise fast behind the shoulder also tilt the layers there; no number is given for
that here. The price of even, square cells is columns: 152 on the axis where 32 had done.

`margin` may be one number, or rows of x and the number there, for a flow whose shock stands far off the rear cone and may still move. The two sharp made-up cases go from 0.12 at x = 40 to 0.16 at 60.

## What got in the way

An outer line that copied the front's slope at the plane started too steeply, because a measured front is steep and round just at a tip: a scaled Jacobian of 0.45 at the top of the plane. Its slope is
now taken from a block's length behind the tip.
