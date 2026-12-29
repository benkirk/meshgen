// A layered mesh in the plane as points by column and layer, and what is measured on it.

#ifndef MESHGEN_GRID_H
#define MESHGEN_GRID_H

#include "columns.h"
#include "outline.h"

#include "libmesh/enum_elem_type.h"

#include <limits>
#include <vector>

namespace libMesh
{
class MeshBase;
}

namespace meshgen
{

struct Grid
{
  using Real = libMesh::Real;

  unsigned int across = 0, up = 0; ///< nodes along the wall, and up a column
  bool closed = false;             ///< the last column's neighbour is the first
  std::vector<Complex> points;     ///< along the wall first, as columns.h numbers them

  const Complex & at(unsigned int i, unsigned int j) const { return points[i + std::size_t(across) * j]; }

  /// The mesh of every n-th column and layer.
  Grid every(unsigned int n) const;

  /// The same mesh with every length so many times as long: 1e-3 for metres from mm.
  Grid scaled(Real by) const;

  /// Fill the empty `mesh` with it. For QUAD9 every second column and layer is of middle nodes.
  void fill(libMesh::MeshBase & mesh, libMesh::ElemType type, const SideNumbers & numbers = {}) const;
};

struct GridMeasures
{
  using Real = libMesh::Real;

  Real scaled_jacobian = 1;  ///< the smallest at a corner of a cell
  Real growth = 1;           ///< the largest ratio, either way, between neighbouring cells on a column
  Real first_cells = 1;      ///< the same between the first cells of neighbouring columns
  Real skew = 0;             ///< the largest angle between a column and the normal of its layer, degrees
  Real turn_jump = 0;        ///< the largest change, from one column to the next, of the angle by which a layer turns there
  unsigned int turn_column = 0, turn_layer = 0; ///< where that is: the first of the two columns
};
GridMeasures measure(const Grid & grid);

/// The largest ratio, either way, between neighbouring spacings of nodes at `places` along a wall; `every`: of every n-th of them, as
/// a coarser level of a family has them.
libMesh::Real neighbours(const std::vector<libMesh::Real> & places, unsigned int every = 1);

/// Where the layers over a corner of the wall are looked at: on columns whose foot is within `reach` of it, from a height of `above`
/// over their foot to one of `below`.
struct OverCorner
{
  Complex corner;
  libMesh::Real reach, above, below = std::numeric_limits<libMesh::Real>::infinity();
};
/// The layers' kink there: the largest angle, in degrees, by which one turns at a node. The outer boundary is not looked at. A layer that
/// is rounded over the corner halves it with each level; one with the corner's own bend in it does not.
libMesh::Real kink(const Grid & grid, const OverCorner & where);

/// How the outer boundary faces a stream: over its sides, the least angle, in degrees, by which one is tilted against it. Where it is
/// above 0 the outward normal dotted with the stream is negative and the stream comes in; at 90 the side is square to it; below 0 the
/// stream would leave through a boundary that is meant to let it in. `column`: the first of that side's two.
struct Facing
{
  libMesh::Real least;
  unsigned int column;
};
Facing facing(const Grid & grid, Complex stream);
/// Throws std::runtime_error if that is less than `least`, in degrees.
void require_facing(const Facing & found, libMesh::Real least);

/// The solver's axis rule: the largest angle, in degrees and over the layers, at which one meets the line y = 0 off square, on the
/// first or on the last column. By the parabola through its node there and the next two, so that a smooth layer's own curvature is
/// not counted.
libMesh::Real axis_angle(const Grid & grid, bool last);

} // namespace meshgen

#endif
