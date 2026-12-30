// The gradient of a field at the nodes of any mesh, without columns, and the distances that Poisson's field and the smoothed eikonal's give with it. Arms of
// docs/SPRINT-b4-wall-distance.md and docs/SPRINT-eikonal.md, measured beside the exact distance (wall_distance.h) and not products.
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

/// A smoothed distance, and at how many nodes there is none.
struct Smoothed : FromWall
{
  std::size_t lost = 0;
};

/// From the field w of solve_smoothed (field.h), its gradient and its length e: the distance -e ln w, and the direction in which w falls. Where w is not over 0,
/// as between nodes too far apart for e, there is neither: the distance is infinite, the direction is nothing, and the node is counted as lost. The direction
/// means little near an outer side let no flux through, as for poisson_distance.
Smoothed smoothed_distance(const std::vector<libMesh::Real> & w, const std::vector<libMesh::RealGradient> & gradient, libMesh::Real e);

} // namespace meshgen

#endif
