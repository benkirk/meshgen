// The distance from every node of a mesh to its wall, and the unit direction away from the wall, exact for the mesh's own wall:
// the straight or curved sides of its cells that lie in the side sets named as wall.
//
// THE NEAREST POINT ON A SIDE. A straight edge and a triangle have formulas. On a curved edge the distance is stationary at the
// roots of a polynomial of degree 3, and on a four-node face, which may be twisted, of degree 5. All the roots are found, so that
// none of the places where the distance may be least is missed.
//
// THE DIRECTION is from the nearest point to the node. Where several points are equally near, to 1e-12 of the mesh's size, it is the
// average of the directions from them, each point counted once; if they cancel, the one from the lowest-numbered side. Two such points
// that differ only because a distance hardly changes about its least are one point. At a node of the wall it is the average of the
// normals, into the mesh, of the wall's sides that meet there. Sides are numbered by cell, then by the side's number on it.
//
// THE SEARCH goes down a tree of boxes round the sides, and passes over a box that is further off than the nearest point found so far,
// by more than a tie allows. It only says which sides to look at: the rest is the same code as for the plain search, which looks at all.
//
// Nothing here is of the plane or of one type of cell: what counts is the side. The normals' sign is by libMesh's order of a side's
// nodes, which holds for a cell that is not turned over: look for faults first (faults.h).

#ifndef MESHGEN_WALL_DISTANCE_H
#define MESHGEN_WALL_DISTANCE_H

#include "libmesh/id_types.h"
#include "libmesh/libmesh_common.h"
#include "libmesh/point.h"

#include <array>
#include <vector>

namespace libMesh
{
class MeshBase;
}

namespace meshgen
{

/// A place on a wall side where the distance from some point may be least.
struct Foot
{
  libMesh::Point from;       ///< from the point asked about to the place
  libMesh::Real u = 0, v = 0; ///< the place, by the side's own coordinates from -1 to 1; a triangle has none
  libMesh::Real distance = 0;
};

struct WallSide
{
  enum class Shape
  {
    straight_edge, ///< of two nodes
    curved_edge,   ///< of three, the last in the middle
    triangle,
    face, ///< of four nodes, flat or twisted
  };
  Shape shape = Shape::straight_edge;
  unsigned int number = 2; ///< of nodes
  std::array<libMesh::Point, 4> points;
  std::array<libMesh::dof_id_type, 4> nodes{};

  /// Add to `feet` the places where the distance from `p` may be least. The least of them is the side's nearest point.
  void feet(const libMesh::Point & p, std::vector<Foot> & feet) const;

  /// The point at a place, not for a triangle.
  libMesh::Point at(libMesh::Real u, libMesh::Real v) const;

  /// The unit normal at a place, into the mesh; nothing for a side of no size.
  libMesh::Point normal(libMesh::Real u, libMesh::Real v) const;
};

/// The sides of `mesh` in the side sets `wall`, in order, each once. Throws for a set the mesh does not have, for none, and for a
/// side of another shape.
std::vector<WallSide> wall_sides(const libMesh::MeshBase & mesh, const std::vector<libMesh::boundary_id_type> & wall);

/// By node number.
struct FromWall
{
  std::vector<libMesh::Real> distance;
  std::vector<libMesh::Point> direction; ///< unit vectors
};

/// At every node of `mesh`, from the side sets `wall`. The mesh need not be prepared for use.
FromWall wall_distance(const libMesh::MeshBase & mesh, const std::vector<libMesh::boundary_id_type> & wall);

/// The same, by trying every wall side at every node: what the search is checked against, to the bit.
FromWall wall_distance_plain(const libMesh::MeshBase & mesh, const std::vector<libMesh::boundary_id_type> & wall);

} // namespace meshgen

#endif
