# meshgen (working name)

A mesh generator for layered quad and hex meshes about blunt and pointed bodies in high-speed flow. The mesh is
extruded from a body's surface mesh along the lines of a scalar field that is constant on the body: a potential,
after Vassberg's electrostatic analogy. Such lines leave the wall along its normal and do not cross.

**Status: the proof of concept's first stage, in Python, is done. The generator, in C++, makes 2D meshes: nested levels of
quads from a wall's outline. The companion solver has run on them.** The repository is local; it is published only if the
preliminary work pans out.

## What it is meant to do

- **Input:** a closed body carrying a quad surface mesh (a polyline in 2D). A forebody with no back is closed by
  an extension that is discarded afterwards.
- **Output:** an all-quad or all-hex mesh in Exodus II, at nested levels of refinement. Hybrid elements are a
  long-term goal.
- **The outer boundary** comes from a level of the field, from a distance in body lengths, or from the shock of
  a flow solution, in a loop that rebuilds the mesh.
- **Spacing** along each line follows a written law: a first-cell height and a growth rate.
- **A wall distance** on any mesh, exact for the mesh's own wall, with a unit direction away from the wall, is a second capability: `mesh_distance`,
  below. A smoother direction by Poisson's equation was measured and not taken (`docs/SPRINT-b4-wall-distance.md`); the smoothed eikonal's was chosen and is not yet a product (`docs/SPRINT-eikonal.md`).

It is a companion to a finite element flow solver that reads its meshes; it contains none of that solver's code.

## Layout

| path | what it is |
|:--|:--|
| `docs/` | the plan, the decisions, notes with their sources |
| `etc/` | the Python environment: its pins, the versions they resolved to, and the script that builds and activates it; and `etc/image`, the base image the C++ is built in |
| `bin/dev` | runs a command inside that image |
| `python/meshgen/` | code the experiments share |
| `experiments/` | the proof of concept's scripts on analytic shapes, each with a `REPORT.md`: `experiments/a1-exact-fields/` in Python, `experiments/b1-field/`, `experiments/b2-generator/`, `experiments/b2-tip/`, `experiments/heg-cylinder/`, `experiments/b3-ellipses/`, `experiments/flare/`, `experiments/double-cone/`, `experiments/b4-wall-distance/` and `experiments/eikonal/` in C++ |
| `src/` | the generator's library, in C++ on libMesh: the Exodus II reader and writer, the fault check, the comparison of two meshes, the reader of case files, measured fronts, meshes of straight columns, the field and its gradient, with columns and without, the wall distance, linear panels, two analytic shapes; outlines, spacing laws, lines, sliding, and the generator that puts them together (`src/generator.h`) |
| `apps/` | its programs: `mesh_check`, `mesh_distance`, `mesh_same` and `mesh_sample` |
| `test/py/`, `test/cxx/` | checks that run in seconds |
| `examples/` | sample general meshes (none yet) |

## The generator, in C++

With Docker installed, at the top of any checkout or worktree. `bin/dev` runs a command in the image `etc/image` names, which
holds libMesh and the build tools; the first use downloads it.

```sh
bin/dev cmake -S . -B build -G Ninja
bin/dev cmake --build build
bin/dev ctest --test-dir build --output-on-failure
```

Without the image, a libMesh 1.9 with Exodus should do, though that has not been tried: set `LIBMESH_DIR` to where it is
installed and drop `bin/dev`.

```sh
bin/dev build/mesh_sample annulus4 build/annulus.e    # or annulus9, shell8, cone4, cone9
bin/dev build/mesh_check build/annulus.e              # what a mesh holds, and what is wrong with it
bin/dev build/mesh_distance build/annulus.e build/annulus-distance.e 1    # the same mesh, with the distance to side set 1
```

`cone4` and `cone9`, a double cone's meridian in QUAD4 or QUAD9, come from the generator; `apps/mesh_sample.C` shows how it is
called. `mesh_check` looks for cells turned over or flat, boundary sides not in exactly one side set, inner sides in one, sides of more
than two cells, two nodes at one place, and nodes of no cell. What its Jacobian test proves, and does not, is in `src/faults.h`.
`mesh_distance FILE OUT SIDE-SET...` writes the mesh again with the distance to the nearest wall side and the unit direction from it at every node, as the nodal fields
`wall_distance`, `wall_direction_x`, `wall_direction_y` and, in 3D, `wall_direction_z`; `experiments/b4-wall-distance/REPORT.md` says what to know before using it.
`mesh_same A B` says whether two meshes are the same bit for bit, and what differs. `experiments/baseline.sh` runs every job of the experiments and keeps
what it makes; `experiments/same.sh` compares two such runs, before and after a change of the code.
The files are netCDF-3 with 64-bit offsets.

## The experiments, in Python

With conda installed, from bash or zsh at the top of any checkout or worktree:

```sh
source etc/config_env.sh    # builds the environment the first time, then activates it
pytest test/py
```

Checkouts are nested: this one is `meshgen/main`, and a worktree for a topic sits beside it as `meshgen/<topic>`.
The environment lives in the main checkout and worktrees share it.

## License

The code, and everything else in this repository: MIT, see [LICENSE](LICENSE).

The mesh files handed out with it, of the HEG cylinder and of the generic shapes (the stacked ellipses, the double cone sample): Creative Commons
Attribution 4.0 International (CC BY 4.0), see [LICENSE-MESHES](LICENSE-MESHES). They are not kept in git; the reports give the commands that
make them. Anyone may use, change and share them, with credit. A line that will do:

> Mesh: Benjamin Kirk, made with meshgen, CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/)

Say so if you changed the mesh. Meshes you make yourself with the program are not covered by this: they are yours to license.
