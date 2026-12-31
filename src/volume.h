// Layered meshes of HEX8 over a surface of quads: the shell of straight columns on which the field is solved, and the field in it.
//
// A column stands on each node of the surface, and all have as many nodes. Node (i, j) is the surface's node i on layer j, numbered along the surface first, then up; layer 0
// is the wall. The cell over quad q between layers j and j + 1 is q + quads * j, its first four nodes the quad's below and the others those above. The side sets are those of columns.h.

#ifndef MESHGEN_VOLUME_H
#define MESHGEN_VOLUME_H

#include "surface.h"

#include "libmesh/parallel.h"

#include <vector>

namespace libMesh
{
class MeshBase;
}

namespace meshgen
{

struct Volume
{
  std::vector<Surface::Quad> quads;
  std::size_t columns = 0;
  unsigned int up = 0; ///< nodes along a column
  std::vector<libMesh::Point> points;

  std::size_t node(std::size_t i, unsigned int j) const { return i + columns * j; }
  const libMesh::Point & at(std::size_t i, unsigned int j) const { return points[node(i, j)]; }

  /// One layer as a surface.
  Surface layer(unsigned int j) const;

  /// Fill the empty `mesh` with it: not prepared for use, so that it can be looked over first (faults.h).
  void fill(libMesh::MeshBase & mesh) const;
};

/// How far from a point inside a shape one gets out of it along a unit vector. For a shape that is convex.
libMesh::Real way_out(const Shape & shape, const libMesh::Point & from, const libMesh::Point & along);

/// Straight columns along the body's normals from the nodes of `wall`, which lie on `body`, to `outer`, a layer at each of `heights`, fractions of a column's length from 0 to
/// 1. The last layer is on `outer` to round-off. For a body that is convex: over another the columns meet.
Volume straight_columns(const Surface & wall, const Shape & body, const Shape & outer, const std::vector<libMesh::Real> & heights);

/// The shell's layers.
struct ShellLayers
{
  unsigned int number = 0;
  libMesh::Real first = 1e-4; ///< the first one's part of each column's length; the others grow by one factor
};

/// The field between a body, where it is 0, and the surface around it, where it is 1, on a shell of straight columns, with its direction at the shell's nodes: the gradient
/// averaged over a node's cells (recover.h). On the wall and on the outer surface the field is constant, so there the direction is the shape's own normal, exactly.
///
/// By multigrid (field.h), on as many ranks as `comm` has. Throws if the shell has faults.
class ShellField
{
public:
  ShellField(const libMesh::Parallel::Communicator & comm, const Surface & wall, const Shape & body, const Shape & outer, const ShellLayers & layers);

  Volume shell;
  std::vector<std::array<Across, 4>> across; ///< the wall's quads' neighbours
  std::vector<libMesh::Real> phi;            ///< by the shell's nodes, as the next
  std::vector<libMesh::Point> direction;     ///< unit vectors, along which the field grows
  libMesh::Real recovered_off_wall = 0, recovered_off_outer = 0; ///< how far the gradient itself was from the normal there, at most, in degrees: a measure of its error
};

/// The angle between two vectors, in degrees.
libMesh::Real degrees_between(const libMesh::Point & a, const libMesh::Point & b);

} // namespace meshgen

#endif
