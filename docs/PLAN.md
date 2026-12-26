# The plan: layers extruded along the lines of a field

Status: **a plan, agreed in outline, nothing built** (2026-12-26). The decisions listed under "Decisions on
record" are the user's. Everything else is proposed.

**The companion solver.** The generator is a companion to fins2, a finite element solver for high-speed
compressible flow. fins2 is private. Where this plan gives a measured requirement, the measurement was made with
fins2 and is stated here as a number without its internal reference.

**How to read the evidence.** **[M]** measured with fins2. **[L]** from the literature, "read" or "abstract".
**[I]** inferred. **[S]** computed once by a scratch script during planning, on 2026-12-26, and not reviewed: each
such number is repeated in `experiments/a1-exact-fields/` before anything rests on it.

## Context

- A new shape needs a hand-made grid today. The solver's 2D meshes are refinements of older structured grids,
  and no stretching law is written down for them. Only analytic shapes (an annulus, Ringleb's flow, a sphere)
  have builders.
- The user's outline: a generator whose input is a closed surface in 2D or 3D carrying a quad mesh, perhaps with
  a "faked" closure of a blunt forebody. The mesh is extruded from it; templates that remove columns are a
  stretch goal. The field that drives the extrusion may come from a boundary element method (BEM), a finite
  element solve, or a mix. For scale, a simpler topology may be extruded and the volume then refined and
  smoothed. The same machinery may give a wall distance.
- The method is Vassberg's (2000): charge the surface to a constant potential and extrude the surface grid along
  the field lines. They leave the wall along its normal and do not cross.

## The end in mind

The proof of concept is done when the user can decide, from measurements, whether to build the generator out:

1. **A shape with no grid.** A 2D or axisymmetric shape with a compression corner is meshed from its closed
   outline, a first-cell height, a growth rate and an outer-boundary rule. Nothing else is drawn. Three nested
   levels pass the mesh checks; the solver reaches a steady state on each; the answers settle between levels
   within bars agreed before the runs. The candidate shape is a double ogive.
2. **The hardest shape we can check.** On the double cone, with an existing mesh's wall nodes, the field-line
   mesh is laid beside that mesh and a straight-column mesh: cell measures at the tip, the corner and the
   shoulder, and then the solver's wall heating, pressure and skin friction on all three. This uses a private
   mesh and is done outside this repository.
3. **The competitors run the same course.** Straight columns between wall and outer boundary, and smoothed
   normals, on the shapes of items 1 and 2. If they pass wherever field lines pass, the record says the field
   buys nothing in 2D.
4. **Tests from theory.** The field solver and the tracer are tested against exact fields, with measured orders.
5. **The wall distance.** The toolkit computes a wall distance on a mesh with the same solver, tested against the
   exact distance.
6. **Real 3D.** A sphere's quarter first, against an existing mesh of it; then the double ogive in 3D. At zero
   angle of attack its 3D answer must agree with its axisymmetric one, a test that needs no reference.
7. **A recommendation.** What to build next, what failed, and what a solver could use from such a mesh.

## The terms

| term | meaning |
|:--|:--|
| body | the closed surface the mesh grows from: a polyline in 2D, a quad mesh in 3D |
| faked closure | a part of the body that is not real, added so the body is closed; its columns are discarded |
| outer boundary | where the mesh ends away from the body |
| field | the scalar that is constant on the body and whose gradient gives the direction |
| line | a gradient line of the field from a body node to the outer boundary |
| column, layer | the mesh nodes on one line; the mesh nodes with the same index along their columns |
| level | one mesh of a nested family: every node of a coarser level is a node of the finer one |
| spacing law | arc length along a line as a function of the layer's index |
| throwaway mesh | a crude mesh of the region, used only to solve for the field |
| straight-column mesh | body nodes joined to outer-boundary points by straight lines; the simplest throwaway mesh, and a competitor |
| skew | the angle between a column and the normal of its layer |
| crowding | the distance between neighbouring lines at a height, over their distance at the wall |
| irregular vertex | a surface vertex where three or five quads meet; its column is a singular column |
| panel | a boundary element: a straight segment in 2D, a flat facet in 3D, carrying a source density |

## Decisions on record

All are the user's, 2026-12-26. Quotation marks hold the user's words.

1. **Quad and hex only in the proof of concept.** The solver will gain hybrid element types in work of its own;
   the generator supports them as a long-term goal, when the solver is ready.
2. **No change to the solver** in the proof of concept.
3. **A public repository of its own:** "the mesh generation can sit in its own public repository but should
   share ideas as much as possible, including the same libmesh base build. we can even commit some sample general
   meshes, just not fins2 solver code".
4. **The solver's mesh helpers may be published here:** "The mesh kit and helpers for analytic shapes can be
   lifted", and "Sphere and cylinder can be public". Read as: the generic helpers (a mesh reader and writer,
   quality measures, the axis check, the fault checks), the builders of analytic shapes, the cylinder's meshes,
   and the 3D sphere's builder and meshes. Not covered without the user's word: the meshes of the solver's other
   cases, the double cone among them.
5. **A private experiment in Python first, then the generator in C++ on libMesh.** The part of the experiment
   that uses a private mesh stays outside this repository.
6. **The wall distance is a second capability of the same toolkit:** "this same toolkit may provide that
   calculation as a different capability sharing machinery". How the solver would read it is the solver's work.
7. **The input is a closed body, faked where needed; the outer boundary has three sources:** "The outer boundary
   could be both a potential level, multiple of body length, Or a shock surface in an iterative mesh improvement
   loop". The closure the user has in mind, "an idea anyway": "The double cone or sphere. We'd extrude the
   surface in x and then extrude. So the layer departs normal there and then wanders. We then throw away the fake
   extruded aft." So the body is carried on downstream as a straight extension; the outflow boundary is the
   column of the last real wall node, which leaves the wall along its normal. Read here, not said: a shock
   surface is closed behind the body as the body is. No side boundary is drawn.
8. **A new shape is the finish line:** "A new shape is the finish line, something with a double cone like
   concavity. I can suggest something as we get closer". The double cone is the private first check.
9. **Real 3D is in the proof, and the shape may be a double ogive:** "Real 3d as well. Perhaps a double ogive that
   gives a compression corner". The same body serves the 2D finish line, as an axisymmetric outline, and the 3D
   one.
10. **The shock loop runs once in this proof, in 2D, on the cylinder.**
11. **The part of stage A that needs no solver run starts first, in a session of its own; the rest is gated.**
    Solver runs are queued behind the solver's own work. Stage B starts on the user's word after gate A, stage C
    after gate B.
12. **A local git repository holds the work:** "a local git repo that will eventually be pushed if the
    preliminary work pans out", in "a nested project/main structure". A push publishes its whole history, so
    nothing private goes into it at any commit.
13. **This plan may state fins2's measured findings as numbers, with the internal references removed.**

## Proposed, waiting on the user

1. **The bars,** before the runs they judge. The first is stage A's: the fraction of a cell within which field
   lines and straight columns count as the same.
2. **The double ogive's dimensions and its tip.** A blunted tip has a good all-quad surface mesh in 3D; a point
   does not.
3. **The repository's name.** "meshgen" is a working name.

The plan decides these, unless the user objects. Finite elements are the generator's first field solver, and
linear panels are the inner solver of a split field, measured in stage A. The meridian plane's own operator
serves planar and axisymmetric meshes alike: a mesh needs smooth lines that do not cross, not the body of
revolution's own potential.

## What the scouting found

**What the solver asks of a mesh.**

- First- and second-order quads and first-order hexes only; Exodus II; boundary conditions bound by side-set
  id.
- A layer must meet a symmetry axis flat. The solver's rule is 0.1 degrees, measured from a parabola through an
  axis node and the next two nodes of its layer. A dent of 3 micrometres in a layer where it met the axis, 1.43
  degrees, cost a blunt nose its convergence on the axis and put a bump of up to 1.75% in the heating beside
  it. [M]
- Layers must be smooth across columns. A uniform refinement that left new nodes on chords between old ones lost
  4.2% of the nose heating, and 14.4% with the new wall nodes on the true circle. [M]
- Wall nodes on the true surface: nodes 0.91 micrometres inside a sphere gave a 1% sawtooth in the heating. [M]
- Orthogonality is not required: lines leaning 17 degrees made no streak. [M] One existing double cone mesh has
  wall lines leaning up to 37 degrees. [S]
- Room outside the shock: 3.1 cells was too few on a sphere. [M]
- An irregular vertex costs something: at a sphere's vertex where three surface patches meet, the wall pressure
  was low by 1.06, 0.63 and 0.35% of the stagnation pressure on three successive levels, cause not proven. [M]
  A Sandia report puts the like print on a Mach 5 sphere down to the jump in surface cell size at the patch
  corners (Couchman 2018). [L, read]
- The solver does not reject an inverted cell, so the generator checks its own. [M]
- Two runs of the solver on one mesh, from different starts, agree in their wall quantities to about 1.5e-6. [M]
  That is the noise floor for a comparison between meshes.

**The field and its solver.**

- **Finite elements on a straight-column mesh are accurate where it matters.** Bilinear elements, wall cells of
  aspect ratio 4e4, the gradient by differences in index space: direction error 0.000 degrees near the wall and
  0.02 at the outer layers, on an off-centre pair of circles with an exact answer. [S]
- **Constant panels are worst near the wall.** The direction error at a wall node grows as the log of panel
  length over height: 4.1 degrees at 1e-4 of a panel. Linear panels cure the direction to second order. [S]
- **A corner is singular for any field.** Where the wall turns, the gradient is zero or unbounded and the corner
  node's line is the bisector, not the normal. Bilinear elements at a 25 degree tip put the first column 8 to 9
  degrees off at every resolution. [S] The user's closure by extension avoids a corner at the outflow, where the
  wall already runs along the extension.
- **Per-level solves do not nest.** The outer ends of the same wall nodes' lines differ between levels by 8e-4,
  3e-4 and 9e-5 of the nose radius. [S] One field and one set of lines must serve every level.
- **Skew depends on the spacing law.** With layers at equal arc length the skew on a smooth nose reaches 5.7
  degrees; at an equal fraction of each line's length, 0.67. At corners it is large either way: 15 to 41 degrees
  at a 30 degree compression corner, 27 at the wall of a 55 degree shoulder. Lines crowd to 0.41 of the wall
  spacing at 100 spacings up the first, and spread 3.9 times at the second. [S]
- **Field lines are not a small change from hand-made columns.** On three existing coarse meshes a field line
  ends up to 5, 2.8 and 14.9 columns from the existing line's end (a cylinder, a blunt nose, the double
  cone). [S] So a comparison of answers mixes line direction with resolution across the lines at the shock.
- **The wall's own expansion.** At the wall the direction is the normal, and at height `h` a line has turned
  from it by `(s'/s) h - (k'/2) h^2`, with `s` the wall's normal derivative of the field, `k` the wall's
  curvature and a prime a derivative along the wall. It is small: a straight normal held for one panel misplaces
  a node by under 1% of a spacing. [S] It is the tracer's start rule.
- **Screened Poisson,** `w - t lap(w) = 0`, `u = -sqrt(t) ln(w)` (Belyaev and Fayolle 2015). Small `t` gives
  offset surfaces, large `t` the Laplace lines. As a distance its slope at the wall is off by
  `sqrt(t) (k1 + k2)/2`. The normalised Poisson distance has slope 1 there and an error of about
  `lap(d) d^2 / 2`. [I, derived twice]
- **In 3D a harmonic field can have saddle points** between surfaces that are not star-shaped, where lines
  part. [I, believed, not shown]

**Precedents.** Vassberg charged one body in free space and, by 2011, used the method for coarse template grids
only [L, read: AIAA 2011-3508; the 2000 paper not opened]. Zhu et al. (2021) solved between a body at 1 and an
offset surface at 0 on a throwaway tetrahedral mesh, and report inverted cells at concave edges [L, read: the
patent text]. Zheng et al. (2018) smooth marching normals with a vector Laplace solve by BEM, which is not
field-line tracing [L, abstract]. Hyperbolic marching (Chan and Steger 1991) needs high dissipation in concave
regions and little at the wall [L, read]. Libraries and hexahedral topology are in the appendix; full citations
are in "Sources".

## The design

**One field, one set of lines, every level a sample.** A point of the mesh is `X(xi, eta)`: `xi` picks a body
point, `eta` a height on its line. The field is solved once, at a resolution that does not depend on the level.
Lines are traced once from the finest level's body nodes and kept as curves. Each level samples them. That is
what makes the levels nest.

**The region has no sides.** The body is closed, by an extension and a cap where it has no back. The outer
boundary is closed too. The field is 0 on the body and 1 on a far surface, and is solved in the shell between.
An axis or a symmetry plane is a true symmetry of the problem.

**The outer boundary, three ways:**

- a distance: the far surface itself, a stated number of body lengths out;
- a level: the mesh ends where that same field reaches a stated value;
- a shock: the far surface is a flow solution's shock, pushed out by a stated margin in cells and closed behind
  the body; the mesh is rebuilt and the flow solved again from the interpolated state.

**The field's solver.** Finite elements on a throwaway straight-column mesh of the shell: bilinear, then
biquadratic.

**A field split at a level** (the user: "If the inner and outer had the same potential value at the match?").
An inner field and an outer field may be joined on a surface that is a level of both. The potential is then
continuous there. So is the lines' direction: a function that is constant on a surface has its gradient along
the surface's normal, from either side. What jumps is the field's strength, and with it the curvature of a line,
not its direction. Lines still do not cross and the level surfaces still nest. [I] A mesh takes direction from
the field and spacing from its own law, so the jump costs it only a jump in the columns' curvature at the match,
to be measured. What the split buys:

- the inner field can be a free body's, by panels and with no volume mesh;
- a level a little way out is a smooth closed surface, its corners rounded, from which straight columns to the
  outer boundary are less likely to fold;
- in the shock loop only the outer field is solved again, so the mesh near the wall does not move between
  passes.

Panels there are linear, never constant.

**The tracer.** From each body node, `dx/ds = grad phi / |grad phi|` by arc length with error control. It
starts with the wall's own expansion. A corner node's column is laid by construction along the bisector, and the
seed rule beside it is stated and tested. The tracer stops with a message where the gradient vanishes.

**The spacing law.** Absolute arc length near the wall, so that a first-cell height is what the input says; a
fraction of the line's length away from it, which is the law with the smaller skew. The blend between them is a
dial to be measured.

**The wall distance.** The same solver, another right-hand side: the normalised Poisson distance on any mesh the
toolkit reads, written as a nodal field. Screened Poisson is the second form. On a mesh the toolkit made itself,
arc length along the columns is a distance at no cost, and the check on the other two.

**Scale** (the user's "extrude coarse, then refine and smooth"). Columns traced from a coarse surface mesh are
refined across columns by a four-point spline in index space, with new wall nodes put on the true wall. The
solver's own meshes are refined that way and keep their heating. [M] A smoothing pass on the volume is not
designed here. Measured as traced-fine against refined-from-coarse, in 2D and then in 3D, where it matters.

**Templates.** Not built. The crowding and spreading heights of stage A say where one would have to act. The
topology that limits them is in the appendix.

## The steps

Each step ends at a gate with a bar set beforehand. One commit a step.

**Stage A: the first experiment** (Python).

- **A1. Redo the scouting numbers** (`experiments/a1-exact-fields/`). Every **[S]** item above, from kept
  scripts, on exact cases: an off-centre pair of circles (a Moebius map); the corner family
  `Im z^(pi/(2 alpha))`; and the check that needs no exact answer, a second solve for the conjugate function,
  which must stay constant along a traced line. Also the split field: the circles joined at an inner level,
  linear panels inside and finite elements outside, against the single field. Gate: each [S] number confirmed or
  corrected, with orders; the split's jump measured.
- **A2. The double cone, three ways** (outside this repository). A straight-column shell about the closed double
  cone from an existing mesh's wall nodes; the field; the lines. Field-line, straight-column and existing meshes
  compared: inverted cells, scaled Jacobian, skew, crowding, the turn of layers across columns, cell widths at
  the tip, corner and shoulder against the corner formulas. The extension in x against one along the wall's
  tangent, and its length. Bar, set beforehand: if field lines lie within a stated fraction of a cell of
  straight columns everywhere, the field buys nothing here and its case rests on the new shape alone.
- **A3. The solver on the three meshes,** two levels, started from existing states by interpolation. Wall
  heating, pressure and skin friction at shared wall nodes, as maximum and rms; whether the difference shrinks
  with the level; against the noise floor. The inviscid case first: it has an exact stagnation pressure and
  runs in minutes.
- **Gate A:** a record, the data, and the user's go or stop for stage B.

**Stage B: the generator** (C++ on libMesh).

- **B0. Ground.** The build on the libMesh base image; the lifted helpers; one Exodus reader and writer; a
  general fault check (corner Jacobians, each boundary edge in one side set).
- **B1. The field from theory.** Finite elements on the shell; A1's exact cases as tests, with orders; linear
  panels on one exterior case.
- **B2. The generator.** Closed outline, extension, the outer boundary by distance and by level, the tracer, the
  spacing law, nested levels. Verified on concentric circles (the exact polar mesh), confocal ellipses, the
  cylinder against its existing levels, and the axis rule with its margin named: bilinear elements gave 0.05 to
  0.08 degrees against the 0.1 limit. [S]
- **B3. The double ogive,** axisymmetric, three levels, with the competitors. Gate: end-in-mind items 1 and 3.
- **B4. The wall distance** on an annulus, an ellipse and the double ogive's mesh, against the exact distance
  and against arc length along the columns. Gate: error and order.
- **B5. One pass of the shock loop** on the cylinder: a mesh by distance, the flow, the shock found in it and
  pushed out by a margin in cells, the mesh rebuilt to it, the flow again from the interpolated state. Gate: the
  cells outside the shock, the layers' angle to it, the wall quantities before and after. The solver has a
  finding that layers lined up with a shock exposed an unsteadiness under one of its two shock-capturing
  operators; the pass shows whether its default has it.
- **Gate B:** the 2D record, and the user's go or stop for stage C.

**Stage C: 3D** (the same code).

- **C1. A sphere's quarter,** first-order hexes, from the sphere builder's surface mesh: a straight-column
  shell, the field, the lines. Against the existing mesh: the fault check in 3D, the smallest scaled Jacobian
  (the existing mesh's is 0.83), the columns from the three-patch vertex, and the time and memory of the solve
  and the trace with node counts. The solver at the coarsest level on both, with the pressure at that vertex.
- **C2. The surface mesh of a body of revolution.** The sphere builder's nose patch and rings, mapped along the
  meridian to the double ogive. A lifted helper made general, not a surface mesher.
- **C3. The double ogive in 3D,** nested levels, with the straight-column competitor. The solver at zero angle
  of attack against the axisymmetric answer of B3, inviscid first; an angle of attack if the user wants one.
- **C4. Close.** The record, failed arms with their data, the recommendation.

## Not in scope

- Making the surface's quad mesh, from CAD or from triangles. It is an input.
- Any change to the solver.
- Templates that change the number of columns, hybrid elements, bodies that are not star-shaped, wakes, several
  bodies.
- A BEM as the only field solver, and a fast multipole or hierarchical one in any role.

## Follow-ons for a solver

- A side file of column and layer ids: partitioning along wall-normal lines, and line preconditioners.
- The size of surface cells across a nose patch's corners, against the pressure deficit at an irregular vertex.
- The skew a solver tolerates away from the axis: one number is on record, 17 degrees, and the corners here
  pass it.
- Ring coarsening outside the shock, in 2D first.
- Second-order quads from the same lines, by sampling at half indices.

## Risks

- **The field may buy nothing in 2D.** An outline in 2D can be meshed many ways. A3 and B3 are built to show it
  if so, and the method's case then rests on stage C.
- **Corners.** Skew of 15 to 41 degrees and columns laid by rule at every corner [S]; the double cone has three.
- **Convex corners in an all-hex mesh.** One line leaves a sharp edge; lines spread 3.9 times by 100 spacings.
  [S] A prism mesher would add normals there; this one cannot.
- **The axis rule's margin** is a factor of two at best. [S]
- **Resolution across the lines moves** when the lines do, at the shock most of all. The comparison reports it as
  a covariate and cannot remove it.
- **3D costs.** A viscous, separated 3D flow is a cluster run. Stage C's levels and hosts are named with the
  bars, before the runs.
- **A pointed tip in 3D** has no good all-quad surface mesh: a patch over a point distorts.

## Verification

- A1's exact cases and the conjugate-function check, orders on three refinements.
- A generated mesh of concentric circles is the exact polar mesh, to the solver's error.
- A mirrored input gives a mirrored mesh; the axis rule on every 2D mesh with an axis.
- Nesting between levels, to a tolerance and not a checksum: last digits move with the processor.
- Every claim of order, speed or accuracy with its mesh sequence and command.
- Solver comparisons are diagnostics between meshes under one solver at a named version. The inviscid
  stagnation pressure, and 3D against axisymmetric, are the tests from theory.

## Appendix: libraries and hexahedra

**Libraries** [L, read in the projects' own repositories, 2026-12-26].

- bempp-cl: last release 2025-04, no commits on its main branch in 2026; flat triangles only; the potential off
  the surface and no gradient; one fixed quadrature rule for every target; on Apple silicon its Numba backend
  only.
- FMM3D (`fmm3dpy`, maintained): potential, gradient and Hessian at targets for point charges; a far-field
  accelerator, not a solver.
- fmm3dbie and pytential evaluate near a smooth high-order surface; Inti.jl (Julia, maintained) documents
  gradient and Hessian kernels, near-surface correction and the screened Poisson kernel.
- Straight 2D panels have closed forms for potential, gradient and Hessian; flat 3D panels for potential and
  gradient (Hess and Smith 1967; Newman 1986).

**Hexahedra** [L, read unless marked].

- A singular column cannot end inside a hex mesh, and a valence-3 column cannot join a valence-5 one (Liu et al.
  2018; Reberol et al. 2019). Each irregular vertex's column runs to the outer boundary.
- Between two closed layers the number of quads changes only by an even number (after Erickson 2014). The
  legal, local family is ring coarsening: a 3-to-1 template, or a 2-to-1 over paired layers, swept round a closed
  band of surface quads (Schneiders; Owen and Shih 2015). No source gives its quality in cells of aspect ratio
  1000.
- A nose cap needs four valence-3 vertices, a closed body eight. [I, Euler's count]

## Sources

Read in full or in the part cited unless marked "abstract".

- Belyaev, Fayolle. On variational and PDE-based distance function approximations. Computer Graphics Forum
  34(8), 2015.
- Chan, Steger. A generalized scheme for three-dimensional hyperbolic grid generation. AIAA 91-1588, 1991.
- Couchman. Comparison of heat flux predictions over the Blottner cylinder and sphere. SAND2018-9167R, 2018.
- Erickson. Efficiently hex-meshing things with topology. Discrete Comput. Geom. 52(3), 2014.
- Hess, Smith. Calculation of potential flow about arbitrary bodies. Prog. Aero. Sci. 8, 1967. (Cited, not
  opened.)
- Liu, Zhang, Chien, Solomon, Bommes. Singularity-constrained octahedral fields for hexahedral meshing. ACM
  Trans. Graph. 37(4), 2018. (As quoted in a survey.)
- Newman. Distributions of sources and normal dipoles over a quadrilateral panel. J. Eng. Math. 20, 1986.
  (Cited, not opened.)
- Owen, Shih. A template-based approach for parallel hexahedral two-refinement. Int. Meshing Roundtable, 2015.
- Peng, Zhang, Kobayashi, Wonka. Connectivity editing for quadrilateral meshes. ACM Trans. Graph. 30(6), 2011.
- Reberol, Chemin, Remacle. Multiple approaches to frame field correction for CAD models. arXiv:1912.01248,
  2019.
- Vassberg. Multi-block mesh extrusion driven by a globally elliptic system. Int. J. Numer. Meth. Engng 49,
  2000. (Abstract.) And AIAA 2011-3508, which summarises it.
- Xiao et al. A tailored fast multipole boundary element method for viscous layer mesh generation. Eng. Anal.
  Bound. Elem. 99, 2019. (Abstract.)
- Zheng, Xiao, Chen, Zhang. Novel methodology for viscous-layer meshing by the boundary element method. AIAA J.
  56(1), 2018. (Abstract.)
- Zhu et al. Prismatic mesh generation based on anisotropic volume harmonic field. Adv. Aerodyn. 3:12, 2021.
  (Abstract; method read in patent application US 2022/0414282.)

## Amendments

- 2026-12-26. First written here, from a private draft that went through five scouting reports, three
  critiques and the user's thirteen decisions the same day. An earlier pass of that draft said the evidence was
  against a BEM near the body; that overstated it. The scratch scripts faulted constant panels near the wall,
  and linear panels gave the direction to second order. The user's split field, joined at a shared level, is a
  design option with a test in A1.
