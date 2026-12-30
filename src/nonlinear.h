// Distances that a nonlinear equation gives: the smoothed eikonal in its own unknown, whose smoothing may grow with the distance (docs/SPRINT-eikonal.md, step E4). By Newton's method, PETSc's
// SNES, each step by a direct solve or by GMRES with multigrid.

#ifndef MESHGEN_NONLINEAR_H
#define MESHGEN_NONLINEAR_H

#include "field.h"
#include "wall_distance.h"

#include <functional>
#include <vector>

namespace meshgen
{

/// What the equation -div(k grad u) + b = 0 has at a point, from u and s = |grad u|^2: k and b, and what each changes by with u and with s.
struct Law
{
  libMesh::Real k = 1, k_u = 0, k_s = 0;
  libMesh::Real b = 0, b_u = 0, b_s = 0;
};

struct Solved
{
  std::vector<libMesh::Real> field; ///< by node number
  int steps = 0;                    ///< of Newton's method
};

/// Solve -div(k grad u) + b = 0 from the guess `start`, with u 0 on the side sets `wall`. On the side sets `outer` the slope is du/dn = n . direction, `direction` by node number; no flux through the
/// others. The mesh as for solve_laplace. It ends when the equation's miss is under 1e-12 of what a source of 1 would be, and what rounding leaves. Throws if it does not get there in `most` steps: PETSc's options
/// reach it with a name of their own (-nonlinear_snes_monitor, -nonlinear_pc_type).
Solved solve_nonlinear(libMesh::MeshBase & mesh, const std::function<Law(libMesh::Real u, libMesh::Real s)> & law, const std::vector<libMesh::Real> & start,
                       const std::vector<libMesh::boundary_id_type> & wall, const std::vector<libMesh::boundary_id_type> & outer = {},
                       const std::vector<libMesh::Point> & direction = {}, Solver how = Solver::direct, int most = 50);

/// How far the smoothing reaches: e = sqrt(floor^2 + (growth d)^2), so `floor`, a length, near the wall and `growth` times the distance far out. Not the larger of the two: the equation holds
/// e's slope, and where that jumps Newton's method comes to a stand.
struct Reach
{
  libMesh::Real floor = 0, growth = 0;
};

/// The smoothed eikonal |grad d|^2 - e lap(d) = 1, with d 0 on `wall`, e as `reach` says at each point, and dd/dn = n . (exact direction) on `outer`: every side that is not wall may be named.
/// With no growth it is solve_smoothed's distance but for the mesh's error. From the exact distance as the first guess, or from `start`.
Solved solve_eikonal(libMesh::MeshBase & mesh, const Reach & reach, const FromWall & exact, const std::vector<libMesh::boundary_id_type> & wall,
                     const std::vector<libMesh::boundary_id_type> & outer, const std::vector<libMesh::Real> & start = {},
                     Solver how = Solver::direct);

} // namespace meshgen

#endif
