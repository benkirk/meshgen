// What the solves share when they run on several ranks (field.C, nonlinear.C). Internal to src/.

#ifndef MESHGEN_RANKS_H
#define MESHGEN_RANKS_H

#include "field.h"

#include "libmesh/mesh_base.h"
#include "libmesh/node.h"
#include "libmesh/numeric_vector.h"
#include "libmesh/system.h"

#include <stdexcept>
#include <vector>

namespace meshgen
{

/// Throw where the solve can not run on the mesh's ranks as asked: by a factorisation, or with only a part of the mesh on each.
inline void look_at_ranks(const libMesh::MeshBase & mesh, Solver how)
{
  if (mesh.n_processors() != 1 && how == Solver::direct)
    throw std::invalid_argument("the direct solver works on one rank only: on several, ask for Solver::multigrid");
  if (!mesh.is_serial())
    throw std::invalid_argument("the mesh to solve on must be whole on every rank");
}

/// The solution of `system`, whose one variable lives at the nodes, by node number: whole on every rank, and the same there to the bit.
inline std::vector<libMesh::Real> by_node(const libMesh::MeshBase & mesh, const libMesh::System & system)
{
  std::vector<libMesh::Number> all;
  system.solution->localize(all);
  std::vector<libMesh::Real> field(mesh.max_node_id());
  for (const auto * node : mesh.node_ptr_range())
    field[node->id()] = all[node->dof_number(system.number(), 0, 0)];
  return field;
}

} // namespace meshgen

#endif
