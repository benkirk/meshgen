# meshgen (working name)

A mesh generator for layered quad and hex meshes about blunt and pointed bodies in high-speed flow. The mesh is
extruded from a body's surface mesh along the lines of a scalar field that is constant on the body: a potential,
after Vassberg's electrostatic analogy. Such lines leave the wall along its normal and do not cross.

**Status: the proof of concept's first stage, in Python, is done. The generator itself is not started.** The repository is local; it is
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
| `etc/` | the Python environment: its pins, the versions they resolved to, and the script that builds and activates it |
| `python/meshgen/` | code the experiments share |
| `experiments/` | the proof of concept's scripts on analytic shapes, each with a `REPORT.md`; the first is `experiments/a1-exact-fields/` |
| `test/py/` | checks that run in seconds |
| `src/`, `apps/` | the generator, in C++ on libMesh (not started) |
| `examples/` | sample general meshes |

## Setup

With conda installed, from bash or zsh at the top of any checkout or worktree:

```sh
source etc/config_env.sh    # builds the environment the first time, then activates it
pytest test/py
```

Checkouts are nested: this one is `meshgen/main`, and a worktree for a topic sits beside it as `meshgen/<topic>`.
The environment lives in the main checkout and worktrees share it.
