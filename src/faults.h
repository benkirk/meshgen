// What is wrong with a mesh, whatever it is a mesh of.
//
// THE CELLS. At each of a cell's points the Jacobian of its own map is taken, scaled by the lengths of the tangents
// there: 1 for a square corner, 0 for a flat one, negative for one turned over. The points are the four corners of a
// QUAD4, the nine nodes of a QUAD9 and the eight corners of a HEX8.
//   QUAD4  the Jacobian is linear along each side, so four positive corners prove the whole cell sound.
//   QUAD9  nine positive nodes do not prove it: the Jacobian can dip below zero between them.
//   HEX8   eight positive corners do not prove it either.
// A mesh in the plane is counter-clockwise, as the solver has it: a clockwise cell is turned over.
//
// THE SIDES. A side is known by its nodes, all of them. A side of one cell is on the boundary and belongs in exactly one
// side set; a side of two is inside and belongs in none; no side has three.
//
// Rules that belong to one kind of case, such as how layers meet a symmetry axis, are not here.

#ifndef MESHGEN_FAULTS_H
#define MESHGEN_FAULTS_H

#include "libmesh/id_types.h"
#include "libmesh/point.h"

#include <array>
#include <cstddef>
#include <string>
#include <utility>
#include <vector>

namespace libMesh
{
class Elem;
class MeshBase;
}

namespace meshgen
{

enum class FaultKind
{
  inverted_cell,        ///< a Jacobian below zero
  flat_cell,            ///< none below zero, one at zero to round-off
  boundary_side_no_set, ///< a side of one cell in no side set
  boundary_side_many_sets,
  interior_side_in_set, ///< a side of two cells or more in a side set
  crowded_side,         ///< a side of three cells or more
  coincident_nodes,     ///< two nodes at one place
  unused_node,          ///< a node of no cell
};

inline constexpr std::array fault_kinds{
    FaultKind::inverted_cell,           FaultKind::flat_cell,            FaultKind::boundary_side_no_set,
    FaultKind::boundary_side_many_sets, FaultKind::interior_side_in_set, FaultKind::crowded_side,
    FaultKind::coincident_nodes,        FaultKind::unused_node};

/// The kind in words, for a report.
const char * words(FaultKind kind);

struct Fault
{
  FaultKind kind;
  std::vector<libMesh::dof_id_type> cells; ///< the cell, or all the cells of the side; empty for nodes
  unsigned int side = 0;                   ///< for a side: its number, from 0, on cells[0]
  std::vector<libMesh::dof_id_type> nodes; ///< for nodes: the two, or the one
  libMesh::Point where;                    ///< the middle of the cell or side, or the node
};

struct MeshReport
{
  std::vector<Fault> faults; ///< empty for a sound mesh
  libMesh::Real smallest_scaled_jacobian = 0;
  libMesh::dof_id_type smallest_at = 0; ///< the cell that has it
  std::size_t boundary_sides = 0;

  std::size_t count(FaultKind kind) const;
};

/// The smallest scaled Jacobian over the cell's points, as above.
libMesh::Real scaled_jacobian(const libMesh::Elem & cell);

/// Look the whole mesh over. It need not be prepared for use, and should not have been (mesh_file.h). Throws for a cell
/// of another type, cells of mixed dimension, a 2D mesh that leaves the plane z = 0, or a coordinate that is not a number.
MeshReport look_over(const libMesh::MeshBase & mesh);

/// The pairs of points that are closer together than the larger of the two's `reach`, the lower number first.
std::vector<std::pair<std::size_t, std::size_t>> close_pairs(const std::vector<libMesh::Point> & points, const std::vector<libMesh::Real> & reach);

} // namespace meshgen

#endif
