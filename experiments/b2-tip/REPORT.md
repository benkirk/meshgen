# A pointed tip on the axis, with the wall graded into it

A double cone, 25 then 55 degrees, sides of length 1, meshed so that its first column is the axis of symmetry ahead of the tip.
2026-12-28. The user's request: "imagine instead the symmetric cone, and we extrude from that surface. this would give us an axis of
symmetry and a highly skewed first cell ... I suspect we want the field lines with 20 degree slidng".

**To repeat it:** build as the README says, then `bin/dev build/experiments/tip` (data/tip.txt, 6 s). It measures; the test is
`test_generator "a pointed tip"`. `mesh_sample cone4` and `cone9` write such a mesh.

The generator already laid the first column on the axis. New is `at_tip` of `wall_nodes`: the wall's spacing at the tip. The first
layer is 1e-4 high, the outer boundary 0.8 off, and there are 64 layers.

| wall spacing at the tip | cap, degrees | columns | cells with a scaled Jacobian under sin 45 | of these, over 0.01 from the tip | angle of layer to axis at 0.001, 0.01, 0.1, 0.8 ahead | first gap over second at the outer boundary |
|:--|--:|--:|--:|--:|:--|--:|
| 0.06, not graded | 0 | 77 | 34 | 34 | 26, 30, 49, 73 | 2.19 |
| 0.02 | 20 | 79 | 27 | 14 | 27, 36, 58, 84 | 1.25 |
| 0.002 | 20 | 85 | 12 | 0 | 36, 59, 76, 87 | 1.15 |
| 0.0002 | 0 | 93 | 3 | 0 | 59, 75, 84, 89 | 1.59 |
| 0.0002 | 20 | 93 | 3 | 0 | 59, 76, 85, 88 | 1.08 |

- **The skew shrinks with the tip's spacing and does not go away.** A layer bends round the tip within about one wall spacing. The first
  cell lies between the axis and the cone, and its scaled Jacobian is the sine of the cone's angle, 0.4226, on any mesh.
- **The grading does most of the work, the slide evens the fan.** Neither has a fault in any mesh.
- **The solver's axis rule is not met near the tip.** Its limit is 0.1 degree off square. With the finest tip and the slide a layer is
  1.5 degrees off at 0.1 ahead of the tip and 0.02 at 0.8; nearer the tip it is worse, and no mesh whose layers follow a pointed
  wall can meet it there. The rule was made for blunt noses.

No solver has run on these meshes.
