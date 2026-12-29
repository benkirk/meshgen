// The gradient of a field at the nodes of any mesh, without columns, and the distance that Poisson's field gives with it. An arm of
// docs/SPRINT-b4-wall-distance.md, measured beside the exact distance (wall_distance.h) and not a product.
//
// Two ways, neither of which knows the plane, the wall or the layers:
//   least squares     the polynomial through the node's own value that is nearest to its neighbours' values: linear, or quadratic where the
//                     cells are. The neighbours are the other nodes of its cells. Each one's miss is divided by its distance to the
//                     power `weight` before it is squared. 2 is what long thin cells about a curved wall need: with less, the many far
//                     neighbours along the wall outweigh the few near ones across it, though the wall's curve puts them out of line.
//                     On quadratic cells it is good to cells 10,000 times longer than tall, and not at 10 million: its terms go by the square of a height.
//   element average   the plain average, over the node's cells, of the gradient of the finite element field in each.

#ifndef MESHGEN_RECOVER_H
#define MESHGEN_RECOVER_H

#include "wall_distance.h"

#include "libmesh/vector_value.h"

#include <vector>

namespace meshgen
{

/// By node number, `phi` too. The mesh is of the plane or of space, of linear or quadratic Lagrange cells of any shape, mixed or not. Throws for a node
/// whose neighbours do not fix the polynomial. A node of no cell gets nothing.
std::vector<libMesh::RealGradient> gradient_by_least_squares(const libMesh::MeshBase & mesh, const std::vector<libMesh::Real> & phi, libMesh::Real weight = 2);
std::vector<libMesh::RealGradient> gradient_by_elements(const libMesh::MeshBase & mesh, const std::vector<libMesh::Real> & phi);

/// From Poisson's field (field.h) and its gradient g: the distance -|g| + sqrt(|g|^2 + 2 phi), and the direction of g. Where g is nothing, so
/// is the direction, and near such a place it means little: as near an outer side let no flux through, which g runs along.
FromWall poisson_distance(const std::vector<libMesh::Real> & phi, const std::vector<libMesh::RealGradient> & gradient);

} // namespace meshgen

#endif
