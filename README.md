# meshgen

A mesh generator for layered quad and hex meshes about blunt and pointed bodies in high-speed flow. The mesh is extruded from a
body's surface mesh along the lines of a scalar field that is constant on the body: a potential, after Vassberg's electrostatic
analogy [1]. Such lines leave the wall along its normal and do not cross.

![Three meshes over a wall that bends inward](experiments/a1-exact-fields/figures/corner_meshes.png)

*Columns (blue) and layers (gray) over a wall with a compression corner (black), where straight normals would run into each other. On the left the
columns follow one field all the way out. The other two pass to a second field, or to straight lines, a little way above the wall
([the report](experiments/a1-exact-fields/REPORT.md)).*

## What works, and what does not yet

This is research code. Names and interfaces will change.

Works today:

- **2D meshes of quads,** QUAD4 or QUAD9, from a wall's outline, in nested levels of refinement. They serve planar flow, or axisymmetric flow as the
  meridian of a body. A finite element flow solver, which is not public, has run on them.
- **Written laws for the spacing:** a first cell's height that may vary along the wall, a growth rate, and finer cells at a shock.
- **An outer boundary** at a distance from the body, along a given curve, or at a level of the field.
- **A wall distance** on a 2D or 3D mesh, exact for the mesh's own wall, with a unit direction away from it.
- **A check for faults:** cells turned over or flat, boundary sides missing from the side sets, and more.

- **3D volumes of HEX8, the first of them:** from a closed surface of quads on a convex, smooth body whose shape is a formula, along the field's lines, in nested levels.
  Tried on [spheres and ellipsoids](experiments/3d-lines/REPORT.md). No flow solver has run on them.

Not yet:

- **3D bodies with planes of symmetry, open ends or edges.**
- **A program that takes any new shape from a file.** A new shape is a short C++ program today: [`apps/mesh_sample.C`](apps/mesh_sample.C) has a small one.
- **A smoother wall direction.** One has been [measured and chosen](experiments/eikonal/REPORT.md), and is not in `mesh_distance` yet.
- **Mixed cell types,** a long-term goal.

## Build and test

You need Docker. `bin/dev` runs a command at the top of the checkout, inside an image that holds libMesh and the build tools. The first use
downloads it, 2.6 GB on disk.

```sh
git clone https://github.com/benkirk/meshgen.git
cd meshgen
bin/dev cmake -S . -B build -G Ninja
bin/dev cmake --build build
bin/dev ctest --test-dir build -j6 --output-on-failure    # about a minute
```

This was tried on a Mac with an arm64 processor. The image exists for amd64 too, where nothing has been tried yet. Without Docker, a libMesh 1.9 with Exodus,
PETSc and hypre should do, also not tried: set `LIBMESH_DIR` to where it is installed and drop `bin/dev`.

## Use

```sh
bin/dev build/mesh_sample cone4 build/cone.e                           # a double cone's meridian, by the generator
bin/dev build/mesh_check build/cone.e                                  # what a mesh holds, and what is wrong with it
bin/dev build/mesh_sample annulus4 build/annulus.e                     # a simple shape; also annulus9, shell8, cone9
bin/dev build/mesh_distance build/annulus.e build/annulus-distance.e 1 # the same mesh, with the distance to side set 1
bin/dev build/mesh_same build/annulus.e build/annulus-distance.e       # whether two meshes are the same, bit for bit
```

- Files are Exodus II, as netCDF-3 with 64-bit offsets. ParaView opens them.
- `mesh_distance` writes the nodal fields `wall_distance`, `wall_direction_x`, `wall_direction_y` and, in 3D, `wall_direction_z`.
  [Its report](experiments/b4-wall-distance/REPORT.md) says what to know before using it.
- What `mesh_check` proves, and does not, is in [`src/faults.h`](src/faults.h).
- The generator itself is called from C++: [`src/generator.h`](src/generator.h) in the plane, [`src/grow.h`](src/grow.h) in space.

## Layout

| path | what it is |
|:--|:--|
| `src/` | the library, in C++ on libMesh: the generator, the field's solvers, the wall distance, the fault check, the Exodus reader and writer |
| `apps/` | the programs above |
| `experiments/` | the measurements, below |
| `test/cxx/`, `test/py/` | the tests, most of them against exact answers |
| `python/meshgen/` | code the Python experiments share |
| `docs/` | the plan and the record of decisions |
| `bin/dev`, `etc/` | the image, and the Python environment |

Each experiment has a `REPORT.md` with what was run, the command, the numbers and what they mean:

| experiment | what it is about |
|:--|:--|
| [`a1-exact-fields`](experiments/a1-exact-fields/REPORT.md) | the proof of the idea in Python, where the answer is known |
| [`b1-field`](experiments/b1-field/REPORT.md) | the field in C++ |
| [`b2-generator`](experiments/b2-generator/REPORT.md), [`b2-tip`](experiments/b2-tip/REPORT.md) | the generator, and a pointed tip on the axis |
| [`heg-cylinder`](experiments/heg-cylinder/REPORT.md), [`b3-ellipses`](experiments/b3-ellipses/REPORT.md), [`flare`](experiments/flare/REPORT.md), [`double-cone`](experiments/double-cone/REPORT.md) | meshes of four bodies |
| [`3d-lines`](experiments/3d-lines/REPORT.md) | volumes grown from a surface, against exact lines |
| [`b4-wall-distance`](experiments/b4-wall-distance/REPORT.md) | the wall distance, and how long it takes |
| [`eikonal`](experiments/eikonal/REPORT.md) | multigrid, solves on several ranks, and a wall direction that turns smoothly at corners |

The first is Python. With conda installed, from bash or zsh:

```sh
source etc/config_env.sh    # builds the environment the first time, then activates it
pytest test/py
experiments/a1-exact-fields/run_all.sh
```

The versions it was run with are recorded for macOS on arm64 only.

The documents in `docs/` are working papers: [the plan](docs/PLAN.md), and a volume each for [the wall distance](docs/SPRINT-b4-wall-distance.md),
[the smooth direction](docs/SPRINT-eikonal.md) and [3D](docs/SPRINT-3d.md). They quote the author's decisions as they were made, and keep what failed beside what worked.

## Reference

[1] Vassberg. Multi-block mesh extrusion driven by a globally elliptic system. International Journal for Numerical Methods in Engineering 49, 2000.
Summarized in AIAA 2011-3508.

## License

The code, and everything else in this repository: MIT, see [LICENSE](LICENSE).

The mesh files handed out with it, of the HEG cylinder and of the generic shapes (the stacked ellipses, the double cone sample): Creative Commons
Attribution 4.0 International (CC BY 4.0), see [LICENSE-MESHES](LICENSE-MESHES). They are not kept in git; the reports give the commands that
make them. Anyone may use, change and share them, with credit. A line that will do:

> Mesh: Benjamin Kirk, made with meshgen (https://github.com/benkirk/meshgen), CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/)

Say so if you changed the mesh. Meshes you make yourself with the program are not covered by this: they are yours to license.
