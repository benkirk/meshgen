# meshgen (working name)

A mesh generator for layered quad and hex meshes about blunt and pointed bodies in high-speed flow. The mesh is
extruded from a body's surface mesh along the lines of a scalar field that is constant on the body: a potential,
after Vassberg's electrostatic analogy. Such lines leave the wall along its normal and do not cross.

**Status: a plan and a proof of concept in progress. Nothing here is built yet.** The repository is local; it is
published only if the preliminary work pans out.

## What it is meant to do

- **Input:** a closed body carrying a quad surface mesh (a polyline in 2D). A forebody with no back is closed by
  an extension that is discarded afterwards.
- **Output:** an all-quad or all-hex mesh in Exodus II, at nested levels of refinement. Hybrid elements are a
  long-term goal.
- **The outer boundary** comes from a level of the field, from a distance in body lengths, or from the shock of
  a flow solution, in a loop that rebuilds the mesh.
- **Spacing** along each line follows a written law: a first-cell height and a growth rate.
- **A wall distance** on any mesh, from the same field solver, is a second capability.

It is a companion to a finite element flow solver that reads its meshes; it contains none of that solver's code.

## Layout

| path | what it is |
|:--|:--|
| `docs/` | the plan, the decisions, notes with their sources |
| `experiments/` | the proof of concept's scripts on analytic shapes, each with a `REPORT.md` |
| `src/`, `apps/`, `test/` | the generator, in C++ on libMesh (not started) |
| `examples/` | sample general meshes |

Checkouts are nested: this one is `meshgen/main`, and a worktree for a topic sits beside it as `meshgen/<topic>`.
