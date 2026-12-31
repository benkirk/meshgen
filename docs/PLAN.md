# The plan: layers extruded along the lines of a field

Status: **stage A, the proof in Python, is done; of stage B, the generator, steps B0 to B2 are done, B3 is paused ("we've
accomplished a lot and I'm happy with a B3 pause for now") and B4 is done, in a volume of its own,
`docs/SPRINT-b4-wall-distance.md`** (2026-12-29). A short sprint after it, also a volume of its own, is done too: `docs/SPRINT-eikonal.md`, multigrid for the field, several ranks, and a direction that turns smoothly at corners (2026-12-30). **Stage C, 3D, begins now, before B5 and gate B, in a volume of its own: `docs/SPRINT-3d.md`** (2026-12-31). The decisions listed under "Decisions on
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
3. **The competitors run the same course.** Straight columns, and smoothed normals, on the shapes of items 1
   and 2. In this proof the field is solved on a straight-column mesh, so a valid one exists wherever the
   method runs: here the field cannot win on whether a mesh can be made, only on being better, by more than a
   bar, in the solver's wall quantities or on a rule the solver still enforces. If it is not better, the
   record says the field buys nothing in 2D in this proof.
4. **Tests from theory.** The field solver and the tracer are tested against exact fields, with measured orders.
5. **The wall distance.** The toolkit computes the exact distance to the wall, and a direction from it, on a mesh. The
   Poisson distance, by the field's solver, is measured against them (decision 30).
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
| throwaway mesh | a crude mesh of the region, used only to solve for the field: straight columns in this proof; a triangulation or tetrahedra unfit for the flow would serve as well |
| straight-column mesh | body nodes joined by straight lines to outer-boundary points, paired by a stated rule (in 2D: equal fractions of arc length between matched break points; in 3D the rule is part of stage C); the proof's throwaway mesh, and a competitor |
| smoothed-normal mesh | columns that start along the wall's normal and are smoothed layer by layer; a competitor, built in B3, in 2D only |
| skew | the angle between a column and the normal of its layer |
| turn of a layer | the angle between a layer's two segments at a node; its jump is the difference between neighbouring nodes |
| crowding | the distance between neighbouring lines at a height, over their distance at the wall |
| irregular vertex | a surface vertex where three or five quads meet; its column is a singular column |
| panel | a boundary element: a straight segment in 2D, a flat facet in 3D, carrying a source density |

## Decisions on record

All are the user's, 2026-12-26 unless dated otherwise. Quotation marks hold the user's words.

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
   cases, the double cone among them. Asked whether the 3D sphere's present meshes go public as they are, their
   lines being taken from another of the solver's cases, the user, 2026-12-26: "Yes on the sphere lines".
5. **A private experiment in Python first, then the generator in C++ on libMesh.** The part of the experiment
   that uses a private mesh stays outside this repository.
6. **The wall distance is a second capability of the same toolkit:** "this same toolkit may provide that
   calculation as a different capability sharing machinery". How the solver would read it is the solver's work.
7. **The input is a closed body, faked where needed; the outer boundary has three sources:** "The outer boundary
   could be both a potential level, multiple of body length, Or a shock surface in an iterative mesh improvement
   loop". The closure the user has in mind, "an idea anyway": "The double cone or sphere. We'd extrude the
   surface in x and then extrude. So the layer departs normal there and then wanders. We then throw away the fake
   extruded aft." So the body is carried on downstream as a straight extension, along x where the real wall
   ends running along x and along the wall's tangent where it does not; the outflow boundary is the column of
   the last real wall node. It leaves the wall along its normal and then leans upstream, as a hand-made mesh's
   exit does, by an amount the far surface sets. The lean is wanted: "Leaning forward gradually with extrusion
   is somewhat desirable because it puts more grid in the shock layer where it will influence the body; not
   just at the exit where it will Have no impact on QoIs" (quantities of interest). Read here, not said: a
   shock surface is closed behind the body as the body is. No side boundary is drawn.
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
14. **The axis rule may loosen.** "The [blunt nose] heating sensitivity may get another fix that makes the
    strict centerline orthogonality less important". So the plan fixes no number for the angle at the axis or
    for the evenness of a layer's turn: each is read against the solver's rule at a named version.
15. **Gate A is a go.** "It is a final go." Stage B starts with B0.
16. **Sliding stays in the generator.** "We will keep sliding and it will earn its keep making isotropic layers when we
    extrude complex bodies". Columns that slide along the field's levels, under a cap on their tilt
    (`python/meshgen/slide.py`), are part of B2, as a control the caller sets.

17. **The license is MIT.** "License is MIT" (2026-12-28).
18. **Layers are spaced to two targets, the wall and a shock,** and the first cell may come from a cell Reynolds number: "I think
    the cylinder wall spacing was adapted to give a specified cell Reynolds number at the wall. Which poses an interesting
    capability question, refining to a shock and target wall spacing". Asked whether that law is part of B2, with the bars: "Yes"
    (2026-12-28).
19. **The new shape is two stacked ellipses, axisymmetric, and replaces the double ogive.** "I made up the ogive, lets refine the
    concept. an ellipse stacked on an ellipse - to make a 2D/axisymmetriv analog to a compression corner. an ellipse on the
    axis of symmetry, 2:1 or N:1 in x:y ratio. then another ellipse at some positive y, so they create a compression corner".
    Asked whether it is B3's shape, "yes"; in 2D, axisymmetric or both, "axisymmetric"; which turn, "we can start with the 30
    degree turn but eventually want something that forces separation Iike the double cone" (2026-12-28). The rest of the
    starting shape was proposed here and not objected to: both ellipses 2:1 with half heights of 1, the first's nose at the origin;
    the corner where the first's slope has fallen to 15 degrees, at (1.055, 0.881), turning by 30 degrees, which puts the second's
    centre at (2.844, 0.434); then a flat from the second's top.
20. **B3's bars.** "Yes on the B3 bars" (2026-12-28), to these as proposed.
    *Meshes, no solver needed.* (1) Three nested levels from the ellipses' numbers alone, no faults, wall nodes on the true ellipses to
    1e-10. (2) The axis rule, under 0.1 degree, on every level. (3) Straight columns and smoothed normals get the same wall nodes, layers,
    first cells and outer boundary, so that only the lines differ; the cells' measures are reported for all three and do not decide.
    *Solver.* (4) All nine runs, three methods on three levels, reach a steady state. (5) On our mesh, peak heating, peak pressure and the
    skin friction curve change by less than 5% between the two finest levels, and so does the separated region's length if there is one.
    (6) To win: our change between those two levels is at least 20% smaller than the better competitor's on at least two of those
    measures, and no more than 10% larger on any other. Anything less, and the record says field lines bought nothing on this shape.
    *The harder turn,* 40 degrees, is held to the same bars, except that an unsteady flow there is recorded as a finding about the flow
    and not as a loss for the mesh.
21. **The HEG cylinder goes before B3's meshes.** "let's support the orchestrators investigation and incorporate any friction
    observed. Let's support orchestrator then come back to the ellipse" (2026-12-28).
22. **B3's columns slide by up to 10 degrees,** not 20: "yes 10 deg" (2026-12-28).
23. **The meshes handed out are CC BY 4.0,** the code stays MIT. "The HEG and all our generic meshes could be Creative Commons shareable -
    recommendation?" CC BY 4.0 was recommended, with a licence file and a README line: "Yes please" (2026-12-28).

24. **The hollow cylinder-flare gets a small fillet at its leading edge, and part of its inside is meshed.** Offered beside a block of cells
    ahead of the sharp edge: "Or we could put a very tight fillet on the obtuse sharp angle and keep a couple inches of the inward
    turning ramp. I actually prefer this but understand the difficulties" (2026-12-28). Radius 50 um, then 100 um as a check that it does not
    matter; the flare at its full length, 219.99 mm; CUBRC's run 14 first: each chosen from options put to the user.
25. **The flare's layers follow the outermost shock, and its outer boundary always faces the stream.** "Outermost then decide. The main thing is
    the outer boundary normal dotted with the free stream must be negative. If we follow the separation shock too closely as the outer
    boundary it can turn inward" (2026-12-28). Whether the separation shock gets layers of its own is decided after the first round.
    After it: "Not yet. We can worry about the internal shocks in a follow on, we can focus on the outer shock" (2026-12-28, relayed by the solver's side).
26. **The flare's bars,** agreed 2026-12-28 ("Agree, but plan first"). (1) Three nested levels, no faults, wall nodes on the true shape to 1e-10 of
    its length. (2) On every face of the outer boundary, on every level and in every round, the outward normal dotted with the free stream is
    negative, and the face is tilted against the stream by 6 degrees or more. (3) At least 24 cells round the fillet on level 0; the wall's
    cells there no longer than 10 times their height. (4) On level 0, neighbouring cells differ by at most 1.10 along the wall and 1.15 away from it.
    (5) Cells across the outer shock at most 200 um on level 0, from 20 mm behind the leading edge. (6) The layers' kink over the compression
    corner about halves with each level, with the shock's fine cells on. (7) Both exits are supersonic outside the boundary layer. (8) The rounds
    stop when the outer shock moves by less than one level 0 cell.

27. **Other free streams follow run 14.** "After run 14 shows viability the orchestrator will request different free streams" (2026-12-28). So a case is
    data: its stream, front, first cells, separation and reattachment are read from a file, and a new stream needs no new code.
28. **The double cone: the sharp body with a short inflow block, the blunt one wrapped, and the bare sharp tip as a stress test.** "we try the
    sharp tip to test the solver and also grid the axis a little upstream, then hold constant x. So we would have a short inflow block". Then,
    of trial meshes: "I like the block as primary but want to try the no block tip to stress the solver at one or two cases. The orchestrator
    will reach out and ask about meshes, I agree the sharp tip block; blunt tip are the better cases with sharp tip no block as a stress test"
    (2026-12-29). The point stays a true point; a tip of 50 um is only a fallback.
29. **The stacked ellipses are parked, and B3's comparison moves to the blunt double cone, CUBRC run 50; it informs and no longer decides.** Asked to
    move the three-way contest there with bars 4 to 6 unchanged: "Yes I like that approach. I can tell you now I like field lines because of
    the lateral smoothing it enables ('sliding beads')"; "We can run some straight columns but the comparison may be more qualitative in the
    shock layer away from the body, eg the triple point where shocks intersect" (2026-12-29). Read here: field lines stay whatever the
    comparison says; straight columns are the one competitor run, smoothed normals are not; the wall quantities of bar 6 are still
    reported, with no win or loss drawn from them; bars 4 and 5 hold for the field's mesh as they are. End-in-mind item 3 is read the same way.
    Not met by it: a shape with no grid (decision 8), which waits with the ellipses.
    **Moved to CUBRC run 42, the sharp body with the bare tip,** the user agreeing (2026-12-29, relayed by the solver's side).
    **Closed after two levels of each:** "No need for more straight lines. I know 'for sure' growing from acute corners will benefit from field lines with
    sliding so the capability stays regardless" (2026-12-29). The user's judgement, not a measurement of this plan's.
30. **B4 is planned again, in a volume of its own:** `docs/SPRINT-b4-wall-distance.md`, "Because we are outgrowing plan.md as a single doc".
    Agreed: "I agree" (2026-12-29). Its bars, decisions and amendments are there and are not repeated here.

## Proposed, waiting on the user

1. **The bars,** before the runs they judge. Proposed to start from: every corner Jacobian positive, with the
   smallest scaled Jacobian reported and no floor; wall nodes on the input surface to round-off; at least as
   many cells outside the shock as the existing mesh has at the same level; and "no better" in the solver's
   wall quantities to mean a change between the two levels within 10% of the straight-column mesh's.
2. **When the ellipses are taken up again,** and with them the harder turn of 40 degrees (decisions 19, 20 and 29).
3. **The repository's name.** "meshgen" is a working name. **Settled 2026-12-30:** it is published as benkirk/meshgen.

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
- Layers must be smooth across columns. A layer that turned by 1.65 to 1.9 degrees at one column and not at
  the next cost 7.9% of the nose heating; with the turn even the loss was 0.09%. [M]
- First cells must be even across columns. Heights alternating by 3.5% are held to account for a further 6.5
  points of that heating, by subtraction; no run has them alone. [M, I]
- Wall nodes on the true surface: nodes 0.91 micrometres inside a sphere gave a 1% sawtooth in the heating. [M]
- Orthogonality is not required: lines leaning 17 degrees made no streak. [M]
- Room outside the shock: 3.1 cells was too few on a sphere. [M]
- An irregular vertex costs something: at a sphere's vertex where three surface patches meet, the wall pressure
  was low by 1.06, 0.63 and 0.35% of the stagnation pressure on three successive levels, cause not proven. [M]
  A Sandia report puts the like print on a Mach 5 sphere down to the jump in surface cell size at the patch
  corners (Couchman 2018). [L, read]
- The solver does not reject an inverted 2D cell, so the generator checks its own. [M]
- Two runs of the solver on one mesh, from different starts, agree in their wall quantities to about 1.5e-6. [M]
  That is the noise floor for a comparison between meshes.

**The field and its solver.**

- **Finite elements on a straight-column mesh are accurate where it matters.** Bilinear elements, wall cells of
  aspect ratio 4e4, the gradient by differences in index space: direction error 0.000 degrees near the wall and
  0.02 at the outer layers, on an off-centre pair of circles with an exact answer. [S] At the wall the
  recovered direction is the discrete normal by construction, the potential being constant there; the solve's
  own evidence is the 0.02 and the lines' ends, 0.003 to 0.004 of a column spacing off at four resolutions,
  which is first order in the nose radius. [S]
- **Constant panels are worst near the wall.** The direction error at a wall node grows as the log of panel
  length over height: 4.1 degrees at 1e-4 of a panel with 32 panels on the half circle, 1.1 with 128. Linear
  panels give the direction to second order when handed the exact density; a solve with them is A1's. [S]
- **A corner is singular for any field.** Where the wall turns, the gradient is zero or unbounded and the corner
  node's line is the bisector, not the normal. Bilinear elements at a 25 degree tip put the first column 8.3,
  9.0 and 9.4 degrees off at 48, 96 and 192 columns: not converging. [S] The user's closure by extension avoids
  a corner at the outflow where the wall already runs along the extension; where it does not, the extension
  follows the wall's tangent.
- **Per-level solves do not nest.** The outer ends of the same wall nodes' lines differ between levels by 8e-4,
  3e-4 and 9e-5 of the nose radius. [S] One field and one set of lines must serve every level.
- **Skew depends on the spacing law.** With layers at equal arc length the skew on a smooth nose reaches 5.7
  degrees; at an equal fraction of each line's length, 0.67. [S]
- **At a corner, skew and crowding are functions of height over wall spacing, not numbers.** For a corner
  whose fluid angle is `alpha`, with `lam = pi/alpha`, wall spacing `ds` and height `h` well above `ds`, the
  layer meets the corner's column off square by `atan(lam I (h/ds)^(lam - 1))` and the next line is
  `(ds/lam)(h/ds)^(1 - lam)` away; `I` depends on the angle only (0.236 for a 30 degree compression corner).
  At a compression corner both worsen without bound, so every finer level is worse at the same place in the
  flow: 35 degrees and 0.33 of the wall spacing at `h/ds` = 100, 48 and 0.21 at 1000. A column along the
  bisector between layers parallel to the walls has 15 degrees and 1.00 at every height. At a convex corner
  both improve with height: a 55 degree shoulder is 27 degrees off square at the wall and 9 at `h/ds` = 100,
  its lines 3.8 spacings apart. The fraction law changes the constants and not the growth. [I, derived; S]
- **Field lines are not a small change from hand-made columns.** On three existing coarse meshes a field line
  ends up to 5, 2.8 and 14.9 columns from the existing line's end (a cylinder, a blunt nose, the double
  cone; computed with the existing mesh's two sides held as lines; the design's closed region is measured in
  A2). [S] So a comparison of answers mixes line direction with resolution across the lines at the shock.
- **The wall's own expansion.** At the wall the direction is the normal, and at height `h` a line has turned
  from it by `(s'/s) h - (k'/2) h^2`, with `s` the wall's normal derivative of the field, `k` the wall's
  curvature and a prime a derivative along the wall. It is small: a straight normal held for one panel misplaces
  a node by under 1% of a spacing at 360 panels a circle, 2.5% at 90. [S] It is the tracer's start rule.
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

## What stage A found on the double cone

On a private mesh, reported outside this repository: one flow, viscous, two levels, one run of each of six meshes. [M]

- **Field lines beat straight columns.** With the same layer spacing, the wall pressure and heating changed between
  levels by 0.45 and 0.46 of what they did on straight columns.
- **Against the existing hand-made mesh they do at least as well, narrowly:** 0.79 and 0.80 of its change, where the
  bar was 0.80 in one of the two. The finer-level answers tie.
- **Sliding did not change the answer,** by more than 0.2%. It improved the cells: the narrowest gap between columns
  at the compression corner went from 0.28 to 0.47 of the wall spacing at the finer level. It stays for complex
  bodies (decision 16), where it is untested.
- **The spacing law is open.** One first-cell height for the whole wall cost accuracy in the heating, and the solver
  did not fully settle at the finer level. The hand-made mesh's layer fractions, put on field lines, gave rougher
  layers: smallest scaled Jacobian 0.67, against 0.89.
- **Not yet made by rule:** the wall nodes and the outer boundary came from the existing mesh, and in some of the
  meshes the spacing did too.

## The design

**One field, one set of lines, every level a sample.** A point of the mesh is `X(xi, eta)`: `xi` picks a body
point, `eta` a height on its line. The field is solved once, at a resolution that does not depend on the level.
Lines are traced once from the finest level's body nodes and kept as curves. Each level samples them. That is
what makes the levels nest.

**The region has no sides.** The body is closed, by an extension and a cap where it has no back. The outer
boundary is closed too. The field is 0 on the body and 1 on a far surface, and is solved in the shell between.
An axis or a symmetry plane is a true symmetry of the problem.

**The outer boundary, three ways:**

- a distance: the far surface is the closed body's offset, extension and cap included, by a stated distance
  in nose radii or in lengths of the real body. That distance is the control on the exit column's lean. On a
  half cylinder closed by an extension the column leans upstream by about 5 degrees a quarter radius up with
  the far surface half a radius off; one radius up it leans 14 degrees with the far surface two radii off, 21
  with it five and 27 with it twenty. With no extension it does not lean. Past five radii the extension's
  length moves the lean by half a degree. [S]
- a level: the mesh ends where that same field reaches a stated value;
- a shock: the far surface is a flow solution's shock, pushed out by a stated margin in cells and closed behind
  the body; the mesh is rebuilt and the flow solved again from the interpolated state.

A line meets the far surface along that surface's normal, so a far surface shaped like a shock gives the exit
column the shock's own inclination there. [I]

**The field's solver.** Finite elements on a throwaway straight-column mesh of the shell: bilinear, then
biquadratic. The throwaway mesh need not be one the flow could use. The user, 2026-12-26: "The field could
also be solved on a Delaunay triangulation or Tets unsuitable for the flow solution so I don't think this is
a long term impediment". That, or panels on the body alone, is the route for shapes on which straight
columns fold. It is not built in this proof; A1 measures the field's direction on a triangulation.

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

**The wall distance.** The exact distance and a direction, as nodal fields on any mesh the toolkit reads, with the
Poisson distance measured beside them: `docs/SPRINT-b4-wall-distance.md`.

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
  linear panels inside and finite elements outside, against the single field. The corner law: skew and line
  spacing at the corner's column against `h/ds`, to `h/ds` = 10000, with the formula beside it. And the split
  field as a corner rule: the same two measures with the match 1, 3 and 10 wall spacings up. The field on a
  triangulation of the off-centre circles: linear elements, the gradient recovered at the nodes, its direction
  error against the exact field and its order. Gate: each [S] number confirmed or corrected, with orders; the
  split's jump measured.
- **A2. The double cone, three ways** (outside this repository). A straight-column shell about the closed double
  cone from an existing mesh's wall nodes; the field; the lines. Field-line, straight-column and existing meshes
  compared: inverted cells, scaled Jacobian, skew, crowding, the turn of layers across columns, cell widths at
  the tip, corner and shoulder against the corner formulas. The extension in x against one along the wall's
  tangent; its length; and the far surface's distance, which is the stronger dial. The exit column's lean
  against height, as a curve for each far surface, beside the existing mesh's. Where each mesh's columns end
  along the outer boundary, to see how much grid the lean moves into the shock layer. The Mach number normal
  to the exit column, outside the boundary layer, read from an existing state by interpolation: a number for
  the record, not a bar.
- **A3. The solver on six meshes,** two levels, viscous: the existing mesh, straight columns, and field lines
  plain and slid, under one or both of two layer spacings. Wall heating and pressure at shared wall nodes, as the
  rms change between levels and the distance from the finest answer on record. (Planned as three meshes with the
  inviscid case first; the user chose viscous runs, and meshes were added as A2 found them worth running.)
- **Gate A.** A record and the data. Six measures of each mesh are tabulated, the field-line mesh beside the
  existing mesh and the straight-column mesh at the same level: cells with a corner Jacobian at or below zero;
  the wall nodes' distance from the input surface; cells outside the shock; the angle at which a layer meets
  the axis; the largest jump in a layer's turn between neighbouring columns; the largest difference between
  neighbouring first cells. The first three are pass or fail. The axis angle and the layer's evenness are
  read against the solver's rule at the version named in the record, and no number for them is fixed here:
  that rule may loosen (decision 14). Then A3's wall heating and pressure, on its six meshes.
  **Stop** if the field-line mesh's wall quantities are no better than the straight-column mesh's, better
  meaning a smaller change between its two levels, and it has no advantage on a rule the solver still
  enforces. Then the record says the field buys nothing a solver can see in 2D in this proof, and stage C
  is argued afresh or dropped. **Go** otherwise. The user sets the bars and makes the call.

**Stage B: the generator** (C++ on libMesh).

- **B0. Ground.** The build on the libMesh base image; the lifted helpers; one Exodus reader and writer; a
  general fault check (corner Jacobians, each boundary edge in one side set).
- **B1. The field from theory.** Finite elements on the shell; A1's exact cases as tests, with orders; linear
  panels on one exterior case.
- **B2. The generator.** Closed outline, extension, the outer boundary by distance and by level, the tracer, the
  spacing law, nested levels. Verified on concentric circles (the exact polar mesh), confocal ellipses, the
  cylinder against its existing levels, and the axis rule with its margin named: bilinear elements gave 0.012
  and 0.009 degrees at the nose axis, at 48 and 96 columns, against the 0.1 limit; 0.08 and 0.05 at the rear
  axis of the test shape, which a real mesh discards. [S]
- **B3. The double ogive,** axisymmetric, three levels, with the two competitors, straight columns and smoothed
  normals. Gate: end-in-mind items 1 and 3. **Changed by decision 29:** the blunt double cone at run 50, by the field's lines and by straight
  columns, with the same wall nodes, first cells, layers and outer boundary. Looked at side by side: where the shocks cross and how sharply,
  the shear layer and jet that leave the crossing, and how far each moves from level to level; then the wall quantities.
- **B4. The wall distance** and a wall direction, with the refactoring before it. Done. Steps, bars and results: `docs/SPRINT-b4-wall-distance.md`.
- **B5. One pass of the shock loop** on the cylinder: a mesh by distance, the flow, the shock found in it and
  pushed out by a margin in cells, the mesh rebuilt to it, the flow again from the interpolated state. Gate: the
  cells outside the shock, the layers' angle to it, the wall quantities before and after. The solver has a
  finding that layers lined up with a shock exposed an unsteadiness under one of its two shock-capturing
  operators; the pass shows whether its default has it.
- **Gate B:** the 2D record, and the user's go or stop for stage C.

**The flare: a mini sprint beside stage B** (decisions 24 to 27). A hollow cylinder 101.70 mm long and 32.5 mm in radius, a 30 degree flare to
x = 219.99 mm, and inside, a 10 degree bevel 56.72 mm long. The mesh runs from 50.8 mm back on the bevel, round the fillet, to the flare's end;
the axis is not in it. The nose stays at x = 0 and the outer wall where it is, so the bevel moves in by 1.8 radii.

- **F1. Ends that do not match.** `close_body` takes an extension for each end, so that a wall whose ends are not mirror images can be closed, and
  an outer curve too. Tests: the closed curve is smooth and goes once round; a wall that closes today gives the same body to the last digit;
  a wrong length is refused.
- **F2. A feature far smaller than the body.** Read in code: the pairing samples a body at 4000 even places, about 0.24 mm apart here, and the
  whole arc is 0.15 mm; and the field's mesh is graded away from corners, not from a joint where only the curvature jumps, so beside the arc
  its spacing would jump by about a thousand times. Both are to follow the wall's curvature. Tests: the exact field about an ellipse whose nose
  radius is 1e-4 of its length, with the order; the fillet's own field against a finer one; every earlier mesh within its bars.
- **F3. Wall spacing where it is wanted.** `wall_nodes` takes sizes at given places: the fillet, the separation, the reattachment. Tests: the sizes
  asked for are met, the growth held, the family still nests.
- **F4. Two checks.** The outer boundary's tilt against a given stream, measured on the mesh's own faces (bar 2). A shock's fine cells close over
  a rounded compression corner (bar 6), on an analytic front. A bug is planted for each.
- **F5. Level 0 at 50 um,** shown to the user before the finer levels; then the family. If a front would break bar 2, the boundary stays further out
  and only the fine layers follow the front.
  The job reads its case from a file (decision 27): the stream, the front, the first cells' stations, the separation and the reattachment, the
  fillet's radius. A second, made-up case at another Mach number is meshed as a test that nothing about run 14 is built in.
- **F6. The rounds** with the companion solver, each on record: what came back, what changed, how far the shock moved. After the first, the
  user decides on the separation shock.
- **F7. The family at 100 um,** on the last front, and what the radius does to the separation. That closes run 14: viable, or not and why.
- **F8. Other free streams,** as the solver's side asks, each a case file and its own rounds, with the same bars. Proposed: where a stream's Mach
  angle is more than 6 degrees, below about Mach 9.6, bar 2 asks for that angle instead.

Gate: bars 1 to 6 on the meshes; 7 and 8 from the solver's runs. **Risks.** The free stream's mean free path is about 61 um at the conditions the
companion solver has used, more than the fillet's radius, so there is no thin shock near the nose to fit, and the flow there is not one the
equations describe well. [I] The bore's contraction, 0.48 in area, is past the usual limit for starting by itself, about 0.61: the mesh takes the
bore's flow as started, as the model was designed for (Gnoffo). [I]

**The double cones, beside stage B** (decision 28). Configurations C and D of Knight and Mortazavi's report, 25 then 55 degrees, mm, x from the sharp
tip: the compression corner at (92.08, 42.94), the shoulder at (153.69, 130.93), the end at 193.68. D has a nose of radius 6.35; by the
drawings' dimensions it is C with 8.68 cut from its tip, to about 0.02. One job makes both. Trials with no flow gave no faults on three levels
for either body, with the block and without. [M, scratch, not in this repository]

- **D1. An inflow plane.** The wall may begin with a stretch of the axis ahead of the tip. The first column then stands square to it, at constant x,
  because the body is mirrored about that plane; the columns behind it lean over to the cone's normal by themselves. Today the generator
  lays the first column of a wall that starts on y = 0 along the axis. The axis stretch gets a side set of its own, apart from the wall.
  Tests: the first column at constant x to 1e-10 of its length; the lines against those of the whole mirrored body; the tip a node on every
  level; each side in one side set; earlier meshes unchanged. A bug is planted for each.
- **D2. The job,** by a case file as the flare's, with one reader for both: a point with a block of given length, a point without, or a radius. A
  made-up case of each in the tests.
- **D3. Level 0 of the sharp body with the block, and of the blunt one,** shown to the user; then the families.
- **D4. The rounds** with the companion solver, on the streams its side asks for. Proposed: CUBRC runs 42 (sharp) and 50 (blunt) in nitrogen, whose speeds
  are within 2% and densities within 3% of each other in the report's Table 12, so that the nose is most of what differs.
- **D5. The stress test:** the sharp body without the block at one or two of the same streams, with the same front, layers and wall spacing on the cone,
  so that the tip is all that differs. What it asks: does the solver settle, and do the pressure and heating away from the tip agree with
  the block's? A failure is a result and is kept.

Proposed bars, not yet agreed: the flare's (decision 26) numbers 1, 2, 4, 5, 6, 7 and 8 as they are. In place of 3: on the blunt nose 12 cells or more
from the axis to the cone on level 0, with the block, no
angle within 0.1 of the tip under 70 degrees. Without the block the tip's cell has 25 degrees on every level, and is exempt.
Open: the block's length (proposed 1), where the mesh ends past the shoulder (proposed 20), whether only the inflow plane is at constant x (proposed) or every
column up to the tip.
**Risks.** At a true tip the heating grows without end as the cells shrink: nothing is read there. [I] The shock starts at the tip, so the layers can not
follow it there. The outer shock turns sharply where the two cones' shocks meet, and the separated flow may be large and slow to settle. [I]

**Stage C: 3D** (the same code). **Planned again in `docs/SPRINT-3d.md`,** whose steps L1 to L7 take the place of C1 and C2; C3 and C4 wait. As first written:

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
- A shape on which straight columns fold, and the triangulator it would need.

## Follow-ons for a solver

- A side file of column and layer ids: partitioning along wall-normal lines, and line preconditioners.
- The size of surface cells across a nose patch's corners, against the pressure deficit at an irregular vertex.
- The skew a solver tolerates away from the axis: one number is on record, 17 degrees, and the corners here
  are two to three times that.
- Ring coarsening outside the shock, in 2D first.
- Second-order quads from the same lines, by sampling at half indices.

## Risks

- **The field may buy nothing in 2D.** An outline in 2D can be meshed many ways. A3 and B3 are built to show it
  if so, and the method's case then rests on stage C.
- **Compression corners get worse with refinement.** The tangent of the skew at the corner's column grows
  15% a level at a 30 degree corner and the lines there close up 13% a level. [I, derived; S] A hand-made mesh
  does not do this. The proof must show one of two things on its finest level: that the solver's answer at
  the corner does not care, or a corner rule that bounds both. The candidate rule is the split field: follow
  the inner field to a match a few wall spacings up, then the outer field, whose inner surface has the corner
  rounded. Columns are still laid by rule at every corner; the double cone has three.
- **Convex corners in an all-hex mesh.** One line leaves a sharp edge; lines are 3.8 spacings apart at 100
  spacings up, and further with height. [S] A prism mesher would add normals there; this one cannot.
- **The axis rule's margin** is about ten at the nose. It does not shrink at the expected rate (0.012 to
  0.009 for twice the columns), which A1 explains. [S] The rule itself may loosen (decision 14).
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
- Gnoffo. CFD validation studies for hypersonic flow prediction. AIAA 2001-1025, 2001. (Pages 1 to 7.) The same flare, sharp, with a
  block of cells ahead of the edge.
- Hess, Smith. Calculation of potential flow about arbitrary bodies. Prog. Aero. Sci. 8, 1967. (Cited, not
  opened.)
- Knight, Mortazavi. Simulation of non-equilibrium hypersonic shock wave boundary layer interactions using the Navier-Stokes equations. CCD
  Report 2018-1, Rutgers University, 2018. (The flare's drawing only, given by the user; the report is not read yet.)
- Liu, Zhang, Chien, Solomon, Bommes. Singularity-constrained octahedral fields for hexahedral meshing. ACM
  Trans. Graph. 37(4), 2018. (As quoted in a survey.)
- Moss, Olejniczak. Shock-wave/boundary-layer interactions in hypersonic low density flows. AIAA 98-2668, 1998. (Pages 1 to 7.) A similar
  flare, and how far back from the edge the flow is rarefied.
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
- 2026-12-26. A second look by a reader who did not write the plan. Five findings were put to the user and
  picked, three in a form the user's own remarks changed: the compression corner stated as a law that
  worsens with each level; a stop rule at gate A, resting on the solver's wall quantities; done-state item 3
  scoped to this proof, with a triangulation named as the long-term throwaway mesh; the exit column's
  upstream lean recorded as wanted, and the far surface defined as its control; and four scouting numbers
  corrected. The sphere's present meshes may be published. Eight lesser findings are deferred.
- 2026-12-26. Stage A closed: the user gave gate A's go, and decided that sliding stays (decisions 15 and 16). A2 and A3
  used a private mesh and are reported outside this repository; what of their results may be stated here is the
  user's to say. The next step's kickoff is `docs/NEXT-b0-ground.md`.
- 2026-12-26. The user allowed the conclusions of A2 and A3 to be stated here, in words with ratios ("Yes", to the text
  as written): the section "What stage A found on the double cone". The mesh, its dimensions, the figures and the
  wall values stay out. The A3 and gate A text now says what ran: six meshes, viscous.
- 2026-12-28. B0 done, its gate met. The reader and writer are libMesh's `ExodusII_IO`, which the solver reads with, so none
  of the solver's helpers was lifted for them; the user agreed to that with the bars. The build and its tests pass from a
  clean clone by the README's commands. fins2 opened a QUAD4 and a QUAD9 annulus and a HEX8 piece of a spherical shell,
  counted their nodes, cells and every side set as written, and took one step on each. The flow answer was not judged. The
  axis rule is not in the general fault check: it belongs to B2.
- 2026-12-28. B1 done: the field by bilinear and biquadratic elements, its direction at the nodes, and linear panels, against
  A1's exact cases (`experiments/b1-field/REPORT.md`). The user accepted the bars before any code was written. All are met but
  two, both on biquadratic elements: the conjugate's drift on the circles falls at order 2.30 from 48 to 96 columns, where the
  bar is 2.7, and at the 25 degree tip on the coarsest mesh the direction is off by 0.55 degrees against bilinear's 0.48. The
  report gives the cause of each. The user's suggestion of a consistent projection of the residual was measured at the wall: no
  gain for the field's strength, and a candidate for the conjugate function there, which sliding uses in B2.
- 2026-12-28. B2 done: the generator (`experiments/b2-generator/REPORT.md`). The user accepted the bars before it was built, and with
  them a law of spacing to two targets (decision 18). All are met. Added to the step's text: the outer boundary may also be a
  curve that is given, which the cylinder needed; and where the outer boundary has a corner pointing at the body, the field is
  1 on a rounded surface just beyond it. The cylinder's exit column leans up to 49 degrees, so its mesh
  covers 83% of today's area; shown the columns, the user said "Cylinder's new exit looks beautiful by the way". Its effect on a flow
  solution is not measured. Sliding evens each side of a corner apart, so the gap jumps across the corner's
  column, by 1.3 times at a cap of 20 degrees; it is left so for now, to be looked at again in B3 ("Yes on both", to that and to the
  commit). The user also asked, "Let's visualize some issues when helpful in case of brainstorming".
- 2026-12-28. A follow-on to B2 at the user's request: a pointed body meshed from its axis of symmetry, the wall graded into the tip, with a
  20 degree slide (`experiments/b2-tip/REPORT.md`). The skewed cells shrink to three at the tip. The solver's axis rule is not
  met near a pointed tip, and cannot be.
- 2026-12-28. The user replaced the double ogive with two stacked ellipses, axisymmetric (decision 19). Wherever this plan says double
  ogive, read that shape: end-in-mind items 1 and 6, decisions 8 and 9 in what they ask of it, step B3 and stage C. Eight versions
  were meshed in a scratch copy, by turn, nose ratio, place of the corner and second ellipse, three levels each: no faults. The bars
  for B3 are not agreed yet.
- 2026-12-28. B3's bars are agreed (decision 20). Before it, at the user's wish, meshes of a published cylinder case for the
  companion solver, the HEG cylinder, radius 45 mm (`experiments/heg-cylinder/REPORT.md`), the first of the generator's meshes meant for a whole flow
  solution. It feeds B5, which wants a shock found on a mesh of ours. The generator gained easing of the first cells' curve, a size at the
  shock that varies along the wall, a refusal that names the layers all columns need, side sets by the solver's numbers, and
  files in netCDF-3, since the companion solver's other machine cannot open netCDF-4.
- 2026-12-28. B3's meshes are made, at 30 and at 40 degrees, with both competitors (`experiments/b3-ellipses/REPORT.md`); the bars that need
  no solver are met. At the corner the layers on the field's lines kinked more sharply than the wall does, and more so with each
  refinement; asked whether to mend it before the solver runs, the user: "Yes". Layers are now rounded over a compression corner, for all
  three ways alike, and the kink halves with each refinement. The field's columns slide by up to 10 degrees (decision 22).
- 2026-12-28. The flare is taken up as a mini sprint beside stage B, with its body, bars and steps F1 to F8 (decisions 24 to 27). The bevel's
  dimensions are from the drawing in Knight and Mortazavi's report. Its columns slide by up to 10 degrees to begin with: "Sliding 10 degrees I bet
  to get a good wrap in the stagnation layer of the filler but we'll see".
- 2026-12-28. F1 to F4 are built and tested, and the job of F5 with a made-up case (`experiments/flare/REPORT.md`). F1 came out simpler than its text: `close_body` finds the
  longer extension itself. A trial level 0 was shown to the user; the family proper waits for the first cells' table from the solver's side.
- 2026-12-28. Run 14's family at a 50 um fillet is finished after three rounds with the companion solver, and bar 8 is met (`experiments/flare/REPORT.md`, "The rounds"). The user allowed its separation and reattachment, and how
  far the shock moved each round, to be published ("Yes"), and then the same for a 100 um fillet with its changes in pressure and heating ("Yes"). F7 is done: the radius moves separation by 1.4 mm, so 50 um is not yet a sharp edge.
  Reacting cases chosen by the solver's side follow.
- 2026-12-29. D1 and D2 are built and tested (`experiments/double-cone/REPORT.md`), with the choices proposed in the step block, which the user took ("Yes please"). The solver's side has asked for five streams and begins with
  one on the sharp body, with both tips.
- 2026-12-29. B3 is looked at again: its bars that need no solver were met on the ellipses, no competitor has been run by the solver, and the user parks the ellipses and moves the comparison to the blunt double cone, as a
  qualitative one (decision 29).
- 2026-12-29. The comparison of decision 29 moves from run 50 to run 42, on the sharp body with the bare tip, so that no block has to be joined to straight columns. Both meshes have the same wall nodes, first cells, layers and
  outer curve.
- 2026-12-29. The comparison of columns is closed (decision 29): both kinds were run on two levels of run 42, and no third level of straight columns is run. Its numbers are not published here.
- 2026-12-29. B3 is paused at the user's word, and B4 is planned again in a volume of its own (decision 30). Its old gate, the Poisson distance's
  error and order against the exact distance, can not be met: that distance has an error of its own about a curved wall, which no mesh removes.
- 2026-12-29. B4 is done (`docs/SPRINT-b4-wall-distance.md`, `experiments/b4-wall-distance/REPORT.md`). End-in-mind item 5 is met: `mesh_distance` writes the exact distance and direction on a mesh in 2D or 3D, and the Poisson distance
  is measured against them. The exact direction stays for now; a smoothed eikonal equation is to be tried in a short sprint of its own, not planned yet.
- 2026-12-29. The detour that B4's decision 10 names is planned and agreed, in a volume of its own: `docs/SPRINT-eikonal.md`. Its bars, decisions and amendments are there and are not repeated here.
- 2026-12-30. That sprint is done (`docs/SPRINT-eikonal.md`, `experiments/eikonal/REPORT.md`). The field can be solved by multigrid, asked for by name; the direct solver stays the default. The solves run on several ranks, with the mesh whole on each, and give
  the field of one rank. Of the smooth directions measured the user chose the nonlinear form of the smoothed eikonal (decision 14 there). It is not a product yet: `mesh_distance` still writes the exact direction.
- 2026-12-31. The repository is published, as decision 12 foresaw: "What meshgen does next is probably push to a GitHub remote. [...] This should come with a scrub of the README too" (2026-12-30). Chosen by the user from options put to them: public at once, at
  https://github.com/benkirk/meshgen, these documents as they are, and before the push a rewrite of the commits that changed the author's address and dropped the session links. Every commit's files, date and subject are as they were; its id is not.
- 2026-12-31. Stage C is begun early and planned again, in a volume of its own, `docs/SPRINT-3d.md`: "Yes I'd like to do this with field lines", and "I agree to the bars". It needs nothing of B5 or gate B, which stay open. New in it: sliding in 3D, as a smoothing held to the
  field's levels. Its bars, decisions and amendments are there and are not repeated here.
