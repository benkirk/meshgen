# B3, first part: meshes of the stacked ellipses, three ways

The plan's new shape (decision 19) with a corner of 30 and of 40 degrees, on three nested levels, by the field's lines and by the two
competitors. 2026-12-28. **No solver has run on them.** The bars are decision 20, the slide decision 22.

**To repeat it:** build as the README says, then

```sh
mkdir -p build/ell
bin/dev build/experiments/ellipses 30 field build/ell      # and 40; and lines, straight, normals: data/30-field.txt and so on, 3 to 13 s each
bin/dev build/experiments/ellipses 40 field - 0.5 20       # slid by up to 20 degrees, no mesh written; this and others: data/sliding.txt
bin/dev build/experiments/ellipses 40 field - 0            # layers at equal distances: data/40-field-unrounded.txt; `- 0 20`: -unrounded-20.txt
bin/dev build/experiments/ellipses 40 normals 2            # another reach of the smoothing
```

**Terms.** *Field*: the field's lines, slid by at most 10 degrees unless said; *lines*: not slid. *Straight*: straight columns, the wall's ends and corner matched with
places on the outer surface and equal parts of the arc length between. *Normals*: a front marched out from the wall along its own normals, their
angles evened out over a reach of 3 times the height.

All have the same wall nodes, layers, first cells (1e-4 on level 0) and outer surface (1.0 off). The field's last column leans a little, so its
mesh ends at x = 3.338 there and the others' at 3.344. Level 0 is 60 x 72 cells, 62 x 72 at 40 degrees.

## The bars that need no solver

| bar | found | |
|:--|:--|:--|
| three nested levels, no faults | none, on all 24 meshes, nor on the others in `data/` | met |
| wall nodes on the true ellipses to 1e-10 | 7e-13 | met |
| the axis rule, under 0.1 degree on every level | field 0.010, 0.003, 0.001; the others 0.005 or less | met |
| the competitors on the same wall nodes, layers, first cells and outer surface | the same nodes; first cells within 4e-6; 1e-15 | met |

## The layers over the corner

The first meshes, slid by up to 20 degrees (`data/*-unrounded-20.txt`), laid every layer at the same distances along all columns. Beside a compression corner the field's lines bend in toward the corner's
own, so equal distances dip into a V, sharper than the wall's own turn and sharper still on finer meshes. The user: "Why are our corners
kinking? I don't think python showed that". It did not in its pictures, which drew layers on the field's levels; its table for equal distances
did (`experiments/a1-exact-fields/data/corner_law.csv`, 24 to 35 degrees off square at 10 to 100 wall spacings up). Levels give no even first
cells: near the corner they would differ by up to 11 times on level 0 (a scratch program, 2026-12-28).

The generator now rounds each layer over the corner, by moving its nodes along their columns (`Request::rounding`): over half its height there, less close to
the wall, nothing at the wall, the outer boundary, or halfway to the next corner or end. All three ways of running columns get it alike. Turn
of a layer from 0.03 above the corner up (*kink*), field:

| turn | | kink, levels 0, 1, 2, degrees | least scaled Jacobian |
|--:|:--|:--|:--|
| 30 | equal distances | 38.6, 43.5, 48.8 | 0.933, 0.919, 0.901 |
| 30 | rounded | 8.4, 4.4, 2.1 | 0.955, 0.956, 0.957 |
| 40 | equal distances | 58.5, 67.8, 77.8 | 0.850, 0.808, 0.757 |
| 40 | rounded | 11.4, 5.6, 2.8 | 0.938, 0.934, 0.926 |

First cells stay within 4e-6 of what was asked, and the angle at the axis changes by 0.001 degree at most. Rounding draws some cells out, so the generator lays the layers with
a smaller growth until none exceeds the one asked: a mesh may need more layers. A body with no compression corner gets the same mesh as before, to
the last digit. **Not tried:** a shock's fine cells close over a corner.

## The cells

Kink as above; *outer nodes*: the widest gap between nodes on the outer boundary over the narrowest, and the largest ratio of neighbours. Levels 0 and 2.

| turn | columns | least scaled Jacobian | skew, degrees | kink, degrees | outer nodes |
|--:|:--|:--|:--|:--|:--|
| 30 | field, not slid | 0.966, 0.961 | 9, 10 | 8.4, 2.1 | 36 to 51; 1.6, 1.4 |
| 30 | field, slid by up to 10 | 0.955, 0.957 | 17, 17 | 8.4, 2.1 | 6; 1.14, 1.05 |
| 30 | field, slid by up to 20 | 0.901, 0.905 | 25, 25 | 8.5, 2.2 | 4; 1.10, 1.08 |
| 30 | straight | 0.892, 0.902 | 25, 25 | 9.9, 3.2 | 12 to 13; 1.40, 1.40 |
| 30 | normals | 0.908, 0.910 | 24, 24 | 9.8, 2.6 | 15 to 19; 1.37, 1.19 |
| 40 | field, not slid | 0.938, 0.926 | 13, 14 | 11.4, 2.8 | 50 to 82; 1.8, 1.5 |
| 40 | field, slid by up to 10 | 0.938, 0.926 | 19, 19 | 11.4, 2.8 | 6; 1.16, 1.06 |
| 40 | field, slid by up to 20 | 0.889, 0.892 | 27, 27 | 11.5, 2.8 | 4; 1.11, 1.07 |
| 40 | straight | 0.873, 0.884 | 27, 28 | 14.5, 4.6 | 11 to 12; 1.34, 1.34 |
| 40 | normals | 0.898, 0.900 | 26, 26 | 13.2, 3.4 | 18 to 23; 1.45, 1.27 |

**Slid by up to 10 degrees the field's lines are better than both competitors in every column of this table,** and the user chose that for B3 (decision 22). At
20 degrees they are about even with them on the cells and better on the outer nodes; not slid, the cells are as good, but the columns crowd
over the corner. All of it is geometry: what it does to a flow is what the solver runs are for.

The normals' reach was picked for them before the rounding came, by the least Jacobian on level 2: 0.5 crosses; 1, 1.5, 2, 3 and 4 gave 0.542, 0.824,
0.880, 0.895 and 0.876 at 30 degrees; 1.5, 2 and 3 gave 0.303, 0.641 and 0.793 at 40.
