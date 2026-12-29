// Straight columns between a body and a surface around it: the throwaway mesh on which the field is solved, and the
// numbering that every layered mesh in the plane shares.
//
// Nodes are numbered along the wall first, then up: node (i, j) is the i-th from the wall's start, on layer j; layer 0
// is the wall. (Along the wall, away from it) is right-handed, so an outline is given clockwise about the body.

#ifndef MESHGEN_COLUMNS_H
#define MESHGEN_COLUMNS_H

#include "libmesh/dof_object.h"
#include "libmesh/enum_elem_type.h"
#include "libmesh/id_types.h"
#include "libmesh/libmesh_common.h"
#include "libmesh/point.h"

#include <vector>

namespace libMesh
{
class MeshBase;
}

namespace meshgen
{

/// The side sets of a layered mesh
enum LayeredSide
{
  wall_side = 1,  ///< the body
  outer_side = 2, ///< the surface around it
  first_end = 3,  ///< then 4, and in 3D 5 and 6: the ends of a piece
  axis_side = 7,  ///< a stretch of the line of symmetry ahead of the body, on layer 0
};

/// Other numbers for the side sets of a layered mesh in the plane, where a solver's case has its own. All must differ, but that an
/// inflow plane, the first column of a mesh with an axis ahead of the body, may have the outer side's.
struct SideNumbers
{
  libMesh::boundary_id_type wall = wall_side, outer = outer_side;
  libMesh::boundary_id_type first = first_end; ///< the first column's side
  libMesh::boundary_id_type last = first_end + 1;
  libMesh::boundary_id_type axis = axis_side;
  unsigned int ahead = 0; ///< so many of the first nodes' spacings on layer 0 are the axis, and not the wall
};

/// How the nodes of a layered mesh in the plane are numbered. A QUAD9's middle nodes count as columns and layers too.
struct Columns
{
  unsigned int across = 0; ///< nodes along the wall
  unsigned int up = 0;     ///< nodes along a column
  bool closed = false;     ///< whether the wall is a closed outline: the last column's neighbour is the first

  libMesh::dof_id_type node(unsigned int i, unsigned int j) const { return i + libMesh::dof_id_type(across) * j; }
};

/// number + 1 values from 0 to 1 whose steps grow by one factor, the first being `first`; 0: all steps alike.
std::vector<libMesh::Real> fractions(unsigned int number, libMesh::Real first);

/// Name the side sets above: the wall, the outer side and so many ends.
void name_sides(libMesh::MeshBase & mesh, unsigned int ends);

/// Add the cells and side sets of a layered mesh whose nodes, numbered as `columns` says, are in `mesh` already, and
/// prepare it for use. QUAD4 or QUAD9.
void connect(libMesh::MeshBase & mesh, const Columns & columns, libMesh::ElemType type, const SideNumbers & numbers = {});

/// Fill the empty `mesh` with straight columns from wall[i] to outer[i], a layer at each of `heights`, fractions of a
/// column's length from 0 to 1. For QUAD9 every second point and height is a middle node: put the wall's on the true
/// wall, not on the chord, or the second order's gain is lost.
Columns build_columns(libMesh::MeshBase & mesh, const std::vector<libMesh::Point> & wall,
                      const std::vector<libMesh::Point> & outer, const std::vector<libMesh::Real> & heights,
                      libMesh::ElemType type, bool closed = false);

/// Where a node is on its column, in a layered mesh however it is numbered.
struct OnColumn
{
  libMesh::Real length = 0; ///< from the wall to the node along the column, by its straight pieces from layer to layer
  unsigned int layer = 0;   ///< 0 on the wall
  libMesh::dof_id_type foot = libMesh::DofObject::invalid_id; ///< the column's node on the wall; invalid if no column from the wall comes here
};

/// By node number. The columns go from the sides in the side sets `wall` through each cell to the side opposite, and on into the next cell. For
/// QUAD4 and HEX8, prepared for use. Throws where two columns meet, as over a wall that a cell has on two sides.
std::vector<OnColumn> on_columns(const libMesh::MeshBase & mesh, const std::vector<libMesh::boundary_id_type> & wall);

} // namespace meshgen

#endif
