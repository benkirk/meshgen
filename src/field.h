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

/// Side sets where a field's slope is in proportion to the field: dphi/dn = -rate (n . along) phi, n the side's unit normal out of the mesh.
struct Leaving
{
  std::vector<libMesh::boundary_id_type> sides;
  std::vector<libMesh::Point> along; ///< by node number, and between nodes by the cells' own functions; empty: n itself, so that the slope is -rate phi
  libMesh::Real rate = 0;
};

/// How the linear system is solved.
enum class Solver
{
  direct,    ///< a factorisation, on one rank only: exact but for round-off, and in 3D the limit is about a million nodes
  multigrid, ///< conjugate gradients with hypre's algebraic multigrid: 3D meshes of two million nodes in 5 GB (experiments/eikonal/REPORT.md). It stops at
             ///< a tolerance, 1e-10 on linear cells and 1e-13 on QUAD9, where its field is the direct one to a thousandth of the mesh's own error. With a decay it is
             ///< 1e-40, so that the field keeps its digits where it is small: to about e^-70 on thin cells, while the direct solve goes further
};

/// Solve lap(phi) - decay phi = -source on `mesh`, prepared for use; with no source and no decay given, Laplace's equation. `decay` is 0 or more, one over
/// the square of a length: the one over which the field falls by a factor e away from its given values. The values given on the side
/// sets named in `values`, a slope in proportion to the field on those of `leaving`, no flux through the others. Linear elements for QUAD4 and HEX8, quadratic for QUAD9. Returns the
/// field by node number.
///
/// On several ranks all of them call it, each with the whole mesh and the same arguments, and each gets the whole field. The matrix and the work on it are shared out; the mesh is not.
/// It must be Solver::multigrid there: the direct solver is refused. Throws for a flat or turned-over cell, and if the solver does not converge. PETSc's options on the
/// command line come after what `solver` asks for: with Solver::multigrid, -pc_type gamg takes PETSc's own multigrid in place of hypre's.
std::vector<libMesh::Real> solve_laplace(libMesh::MeshBase & mesh,
                                         const std::map<libMesh::boundary_id_type, SideValue> & values,
                                         const Source & source = {}, Solver solver = Solver::direct, libMesh::Real decay = 0,
                                         const Leaving & leaving = {});

/// The field between a body, where it is 0, and the surface around it, where it is 1: each is one side set or several.
std::vector<libMesh::Real> solve_field(libMesh::MeshBase & mesh,
                                       const std::vector<libMesh::boundary_id_type> & wall = {wall_side},
                                       const std::vector<libMesh::boundary_id_type> & outer = {outer_side},
                                       Solver solver = Solver::direct);

/// Poisson's field over a wall: lap(phi) = -1, with phi 0 on the side sets `wall` and no flux through the others. A distance can be made of it and
/// its gradient, exact over a flat wall only (docs/SPRINT-b4-wall-distance.md); the exact distance is in wall_distance.h.
std::vector<libMesh::Real> solve_poisson(libMesh::MeshBase & mesh, const std::vector<libMesh::boundary_id_type> & wall = {wall_side},
                                         Solver solver = Solver::direct);

/// The linear form of the smoothed eikonal (docs/SPRINT-eikonal.md): e^2 lap(w) = w, with w 1 on the side sets `wall`. `e` is a
/// length, how far the smoothing reaches. d = -e ln w is a smoothed distance to the wall: smoothed_distance in recover.h.
///
/// On the side sets `outer` d has the slope dd/dn = n . direction, `direction` being the exact one from the wall by node number (wall_distance.h), so that d leaves the mesh as the exact
/// distance does; or, with no direction given, dd/dn = 1. No flux goes through the sides that are neither. With the direction, every side that is not wall may be named: a plane of symmetry
/// gets no flux by it. Where the direction comes in through a side the slope is negative, and the matrix stays positive definite nonetheless over a convex body (experiments/eikonal/REPORT.md, E2).
std::vector<libMesh::Real> solve_smoothed(libMesh::MeshBase & mesh, libMesh::Real e, const std::vector<libMesh::boundary_id_type> & wall = {wall_side},
                                          Solver solver = Solver::direct, const std::vector<libMesh::boundary_id_type> & outer = {},
                                          const std::vector<libMesh::Point> & direction = {});

/// The sides of the side sets `outer`: how many there are, through how many of them `direction`, by node number, comes into the mesh somewhere, and the least n . direction. By the
/// places where the solve looks at it, and by more than round-off.
struct ComingIn
{
  std::size_t sides = 0, inward = 0;
  libMesh::Real least = 1;
};
ComingIn coming_in(const libMesh::MeshBase & mesh, const std::vector<libMesh::boundary_id_type> & outer, const std::vector<libMesh::Point> & direction);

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
