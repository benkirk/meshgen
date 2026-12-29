# B1: the field, in C++

The field solved by finite elements on libMesh, its direction at the nodes, and linear panels, each measured where the answer is
known. 2026-12-28.

**To repeat it:** build as the README says, then

```sh
bin/dev build/test/cxx/test_field     # data/field.txt, 10 s
bin/dev build/test/cxx/test_panels    # data/panels.txt
bin/dev build/experiments/wall_flux      # data/wall_flux.txt
```

The first two are tests and run under `ctest`; the third only measures.

**Terms.** *Columns* counts node spacings along the half body, so biquadratic elements at 48 columns are 24 cells with the same
unknowns as 48 bilinear ones. Layers are 4/3 of the columns, the first a 1e-5 of the gap. *Order* is the power of the spacing with
which an error falls. *Line off* is how far a traced line leaves the true one, and *drift* how far it leaves a level of the
conjugate function, itself solved for; both are lengths. The circles are the unit circle inside another, gaps 0.15 to 0.70. The
ellipses have half axes 2 and 1, inside a confocal one of 2.78 and 2.17.

## The gate

The bars were stated to the user and accepted before any code was written.

| bar | found | |
|:--|:--|:--|
| circles, bilinear, 48 columns: direction 0.03 degrees, line off 2.5e-4, drift 8e-4 | 0.024, 1.5e-4, 4.9e-4 | met |
| ellipses, bilinear, 48 columns: 0.015 degrees, 3e-4, 6.5e-4 | 0.0089, 9.1e-5, 3.0e-4 | met |
| bilinear orders, last two doublings: 1.8 | 1.87 to 2.17 | met |
| biquadratic orders, last two doublings: 2.7 | 3.04 to 4.88, but for one | **missed once** |
| biquadratic against bilinear at 192 columns: direction a fifth, line off a tenth | 1/2700 and 1/7000 on the circles, 1/230 and 1/210 on the ellipses | met |
| corners, 5 from the corner on a wall 48 long, orders: 1.8 at 30 degrees, 1.8 in the last doubling at 90, 0.7 at the 25 degree tip | 2.0 and 3.6 or more; 2.1 and 2.8; 0.8 and 1.1 or more (bilinear, biquadratic) | met |
| there, biquadratic no worse than bilinear | true in 8 of 9 | **missed once** |
| ellipse alone, linear panels, 128 on the half: 0.0075 degrees at any height up to a panel | 0.0049 | met |
| its orders, and the far potential's: 1.8 | 1.89 to 2.08, and 2.0 | met |
| to round-off: a linear field on a skewed mesh, a mirrored mesh, the whole ring against its half | yes | met |

**The first miss.** On the circles the biquadratic drift falls at order 2.30 from 48 to 96 columns; the next doubling gives 3.06.
The conjugate's error is positive at corner nodes and negative at middle ones, so the largest drift depends on where between them
the lines come out. At 48 columns they happen to miss the worst node: 5.7e-6 where a node is off by 7.4e-6. At the nodes the
error falls at orders 2.90 and 2.93, and from 96 columns to 288 the drift times the cube of the columns stays within 0.97 to
1.03. The method is of the third order; the bar as worded is not met.

**The second miss.** At the 25 degree tip at 48 columns the direction is off by 0.55 degrees with biquadratic elements and 0.48
with bilinear ones. Differences of the exact field are off by 0.047 there, so the rest is the solve's: the tip's singular error
spreads along the wall, and elements of either order carry it. At 96 and 192 columns biquadratic elements are ahead, 0.22 against
0.28 and 0.10 against 0.15.

The tests print both misses, and fail for anything else.

## What it says

1. **Biquadratic elements are worth having on a smooth wall.** With the same unknowns the direction falls at order 3.8 to 4.1 and
   is hundreds of times closer at 192 columns.
2. **Only on a curved wall.** With the walls' middle nodes on the chords, lines at 96 columns are off by 1.6e-4, against 1.1e-8
   on the curve and 3.7e-5 for bilinear elements. As A1 found for triangles, the generator has to know the wall between its nodes.
3. **They do not cure a corner.** The first column's error does not fall with the mesh for either element at the tip or the 30
   degree corner: 7 to 9.4 degrees at the tip, and at the 30 degree corner 0.64 bilinear and 2.4 biquadratic. That column is laid
   by rule, as the plan has it.
4. **The conjugate is the weaker of the two fields** with biquadratic elements: third order, and its gradient second.
   Sliding uses it.
5. **The Python is matched** where the cases are the same, to the digits it prints: directions on both shapes, the corners, the
   panels on the ellipse. Line ends differ by 10% or more, the tracers being different. This is a diagnostic.
6. **The solve is not of the plane.** Between two spheres on HEX8 the potential's rms error falls at order 2.2. Its largest error
   falls at 1.7. [I] That is on the lines where three pieces of the sphere meet; it was not traced.

## The wall's charge, by a consistent projection

The user's suggestion, 2026-12-28: recover the gradient at the wall by a consistent projection of the residual, as is done for wall
heat fluxes. Measured by `wall_flux.C`, beside the differences used now:

- **The strength at the wall, and its slope along it:** of the same order, with errors 1.1 to 7 times larger. No gain on these
  layered meshes. The direction there needs neither, being the wall's normal.
- **The conjugate at the wall:** the charge's running sum gives it with no second solve, at the same order or better. On the
  ellipses its errors are from 1.1 times larger to 6 times smaller than the second solve's, on the circles 1.03 to 3.3 times larger.

So it is a candidate for B2 where sliding needs the conjugate on the wall. It also asks nothing of columns, which may matter in 3D.
[I] Not tried at a corner, nor away from the wall, where there is no residual to project.

## How it is done

- **The solve** (`src/field.C`): the elements the mesh has, values held at the nodes of the side sets given, a direct solver, one
  rank. It takes any sound mesh of one cell type.
- **The gradient:** differences from node to node along the wall and up the columns, over three nodes for QUAD4 and five for QUAD9,
  with the mirror image beyond a symmetry line. In the plane only so far. Averaging the cells' own gradients would give second
  order. [I]
- **The panels** (`src/panels.C`): continuous linear strength, exact integrals, a dense solve.
- **The tracer** in `test/cxx/trace.h` is for the tests. The generator's is step B2's.

**Testing the tests.** 50 bugs were planted one at a time in the solver, the panels and the mesh of columns. The first tests let
through seven of 44: five were gaps, since closed. A sixth gap, a mesh with a mirror at one end and nothing known at the other,
came out of the later ones. The two that still pass cannot change an answer: the sign of a slope that is used on both sides of an
equation, and the tolerance of an iteration that starts from a factorisation.

## Limits

- Two smooth shapes and one corner family, all with straight columns that are close to the lines.
- No bar covers the strength of the field, though it is tested (order 2.1 bilinear, 3.1 to 3.6 biquadratic).
- A direct solve will not do for a large mesh in 3D. Stage C needs another solver.
- No body of revolution's own operator; the plan uses the plane's for both.
