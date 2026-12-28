// Layered meshes of two shapes whose geometry is known in closed form, for tests and as samples.

#ifndef MESHGEN_ANALYTIC_H
#define MESHGEN_ANALYTIC_H

#include "libmesh/enum_elem_type.h"
#include "libmesh/libmesh_common.h"

#include <vector>

namespace libMesh
{
class MeshBase;
}

namespace meshgen
{

/// The side sets of both shapes
enum AnalyticSide
{
  wall_side = 1,  ///< the inner radius
  outer_side = 2, ///< the outer radius
  first_end = 3,  ///< then 4, and in 3D 5 and 6: the ends of the piece
};

struct Layers
{
  libMesh::Real inner = 1, outer = 2; ///< radii
  unsigned int number = 8;
  libMesh::Real first = 0; ///< the first cell's height; 0: all layers alike

  /// The number + 1 radii. Heights grow by one factor from cell to cell.
  std::vector<libMesh::Real> radii() const;
};

/// A quarter of an annulus about the origin, from the x axis to the y axis: `columns` cells along the arc, QUAD4 or
/// QUAD9. The ends lie on the axes exactly. A QUAD9's middle nodes are on the arcs, halfway between their corners.
void build_annulus(libMesh::MeshBase & mesh, const Layers & layers, unsigned int columns, libMesh::ElemType type);

/// A sixth of a spherical shell about the origin, the part that a cube's +x face looks out on: `columns` by `columns`
/// cells at equal angles, HEX8. It has no pole.
void build_shell(libMesh::MeshBase & mesh, const Layers & layers, unsigned int columns);

} // namespace meshgen

#endif
