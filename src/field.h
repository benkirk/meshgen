// The field whose lines the mesh follows: Laplace's equation by finite elements on a throwaway mesh, and its gradient at
// the nodes. With a source the same solve is Poisson's equation, and with a term in the field itself it is the linear form of the smoothed eikonal.
//
// The solve knows nothing of columns and takes any mesh of QUAD4, QUAD9 or HEX8. The gradient uses the columns of a mesh
// in the plane: it is taken by differences from node to node, along the wall and up the columns, which stay accurate in
// cells 10,000 times longer than they are tall.

#ifndef MESHGEN_FIELD_H
#define MESHGEN_FIELD_H

#include "columns.h"

#include "libmesh/vector_value.h"

#include <functional>
#include <map>
#include <vector>

namespace meshgen
{

/// The value of the field at a point of a side set.
using SideValue = std::function<libMesh::Real(const libMesh::Point &)>;

/// The source at a point inside the mesh.
using Source = std::function<libMesh::Real(const libMesh::Point &)>;

/// How the linear system is solved.
enum class Solver
{
  direct,    ///< a factorisation: exact but for round-off, and in 3D the limit is about a million nodes
  multigrid, ///< conjugate gradients with hypre's algebraic multigrid: 3D meshes of two million nodes in 5 GB (experiments/eikonal/REPORT.md). It stops at
             ///< a tolerance, 1e-10 on linear cells and 1e-13 on QUAD9, where its field is the direct one to a thousandth of the mesh's own error. With a decay it is
             ///< 1e-40, so that the field keeps its digits where it is small: to about e^-70 on thin cells, while the direct solve goes further
};

/// Solve lap(phi) - decay phi = -source on `mesh`, prepared for use; with no source and no decay given, Laplace's equation. `decay` is 0 or more, one over
/// the square of a length: the one over which the field falls by a factor e away from its given values. The values given on the side
/// sets named in `values`, no flux through the others. Linear elements for QUAD4 and HEX8, quadratic for QUAD9. Returns the
/// field by node number. On one rank. Throws for a flat or turned-over cell, and if the solver does not converge. PETSc's options on the
/// command line come after what `solver` asks for: with Solver::multigrid, -pc_type gamg takes PETSc's own multigrid in place of hypre's.
std::vector<libMesh::Real> solve_laplace(libMesh::MeshBase & mesh,
                                         const std::map<libMesh::boundary_id_type, SideValue> & values,
                                         const Source & source = {}, Solver solver = Solver::direct, libMesh::Real decay = 0);

/// The field between a body, where it is 0, and the surface around it, where it is 1: each is one side set or several.
std::vector<libMesh::Real> solve_field(libMesh::MeshBase & mesh,
                                       const std::vector<libMesh::boundary_id_type> & wall = {wall_side},
                                       const std::vector<libMesh::boundary_id_type> & outer = {outer_side},
                                       Solver solver = Solver::direct);

/// Poisson's field over a wall: lap(phi) = -1, with phi 0 on the side sets `wall` and no flux through the others. A distance can be made of it and
/// its gradient, exact over a flat wall only (docs/SPRINT-b4-wall-distance.md); the exact distance is in wall_distance.h.
std::vector<libMesh::Real> solve_poisson(libMesh::MeshBase & mesh, const std::vector<libMesh::boundary_id_type> & wall = {wall_side},
                                         Solver solver = Solver::direct);

/// The linear form of the smoothed eikonal (docs/SPRINT-eikonal.md): e^2 lap(w) = w, with w 1 on the side sets `wall` and no flux through the others. `e` is a
/// length, how far the smoothing reaches. -e ln w is a smoothed distance to the wall: smoothed_distance in recover.h.
std::vector<libMesh::Real> solve_smoothed(libMesh::MeshBase & mesh, libMesh::Real e, const std::vector<libMesh::boundary_id_type> & wall = {wall_side},
                                          Solver solver = Solver::direct);

/// What is known of a field beyond the first or last column of a mesh that is not closed.
enum class Beyond
{
  nothing,  ///< differences are taken from one side
  mirrored, ///< the column is straight, and the mesh and the field have their mirror images beyond it
  reversed, ///< the same, but the field there is as far below its value on the column as its image is above
};

/// The gradient at the nodes, by node number: of a field `phi` on a mesh numbered by `columns`. Differences over three
/// nodes for QUAD4 and five for QUAD9, whose errors are of the second and fourth order in the spacing. None is taken across a
/// column listed in `breaks`, where the wall or the columns' spacing is not smooth; there the two sides' values are averaged.
std::vector<libMesh::RealGradient> nodal_gradient(const libMesh::MeshBase & mesh, const Columns & columns,
                                                  const std::vector<libMesh::Real> & phi,
                                                  Beyond first = Beyond::nothing, Beyond last = Beyond::nothing,
                                                  const std::vector<unsigned int> & breaks = {});

} // namespace meshgen

#endif
