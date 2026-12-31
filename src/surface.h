// A body in space as a surface of quads, and the true shape its nodes lie on.
//
// A quad's nodes go counter-clockwise seen from outside, so that (first edge, second edge, outward) is right-handed. Nested levels of a surface
// share their nodes: a coarser level's are the first of the finer one's, in the same order and to the bit.

#ifndef MESHGEN_SURFACE_H
#define MESHGEN_SURFACE_H

#include "libmesh/id_types.h"
#include "libmesh/libmesh_common.h"
#include "libmesh/point.h"

#include <array>
#include <cstddef>
#include <vector>

namespace libMesh
{
class MeshBase;
}

namespace meshgen
{

/// A closed, smooth shape about the origin, by formula.
class Shape
{
public:
  using Real = libMesh::Real;
  using Point = libMesh::Point;
  virtual ~Shape() = default;

  virtual Real beyond(const Point & x) const = 0;          ///< below 0 inside, 0 on the shape, above 0 outside; not a distance
  virtual Point onto(const Point & x) const = 0;           ///< the nearest point of the shape. Throws where there is no single one, deep inside
  virtual Point normal(const Point & x) const = 0;         ///< at a point on the shape, outward, a unit vector
  virtual Point image(const Point & direction) const = 0;  ///< the unit sphere laid onto the shape, smoothly and one to one: the point for this unit vector
  virtual Real size() const = 0;                           ///< its largest distance from the origin
};

class Ellipsoid : public Shape
{
public:
  explicit Ellipsoid(const Point & semi_axes); ///< along x, y and z

  Real beyond(const Point & x) const override;
  Point onto(const Point & x) const override;
  Point normal(const Point & x) const override;
  Point image(const Point & direction) const override; ///< stretched along the axes
  Real size() const override;

  const Point axes;
};

class Sphere : public Shape
{
public:
  explicit Sphere(Real radius);

  Real beyond(const Point & x) const override;
  Point onto(const Point & x) const override;
  Point normal(const Point & x) const override;
  Point image(const Point & direction) const override;
  Real size() const override { return radius; }

  const Real radius;
};

struct Surface
{
  using Quad = std::array<libMesh::dof_id_type, 4>;

  std::vector<libMesh::Point> points;
  std::vector<Quad> quads;

  /// Fill the empty `mesh` with it, as QUAD4 in space, for the writer (mesh_file.h).
  void fill(libMesh::MeshBase & mesh) const;
};

/// The surface in a mesh of QUAD4 in space, as the reader gives it (mesh_file.h). Throws for other cells.
Surface surface_of(const libMesh::MeshBase & mesh);

/// A cube's six faces laid on a shape, at equal angles: the nested levels from the coarsest, the finest of `across` by `across` quads a face. On each
/// eight nodes have three quads and the others four. `across` must halve down to the coarsest level.
std::vector<Surface> cubed(const Shape & shape, unsigned int across, unsigned int levels = 1);

/// Each quad made four, for a surface that is no builder's. The nodes there are come first and stay; the new ones, in the middle of the edges and quads, are put
/// on the shape. Where the spacing jumps, it jumps at the same places on the finer surface.
Surface split(const Surface & surface, const Shape & shape);

enum class SurfaceFaultKind
{
  bad_quad,         ///< flat at a corner, or turned over there against the rest of the quad
  open_edge,        ///< an edge of one quad
  crowded_edge,     ///< of three quads or more
  turned_edge,      ///< its two quads face opposite ways
  inward_piece,     ///< a closed piece that faces inward, as a hollow does
  pinched_node,     ///< the quads at it make more than one fan: pieces that touch at a point
  coincident_nodes, ///< two nodes at one place
  unused_node,      ///< a node of no quad
};
inline constexpr std::array surface_fault_kinds{SurfaceFaultKind::bad_quad,     SurfaceFaultKind::open_edge,    SurfaceFaultKind::crowded_edge,     SurfaceFaultKind::turned_edge,
                                                SurfaceFaultKind::inward_piece, SurfaceFaultKind::pinched_node, SurfaceFaultKind::coincident_nodes, SurfaceFaultKind::unused_node};
const char * words(SurfaceFaultKind kind);

struct SurfaceFault
{
  SurfaceFaultKind kind;
  std::size_t quad = 0;                    ///< the quad, or one of the edge's or the piece's
  std::vector<libMesh::dof_id_type> nodes; ///< the edge's two, the two at one place, or the one
};

struct SurfaceReport
{
  std::vector<SurfaceFault> faults; ///< empty for a closed surface that faces outward
  libMesh::Real smallest_corner = 1; ///< the smallest scaled Jacobian at a quad's corner: 1 where it is square, 0 where it is flat
  std::size_t edges = 0, pieces = 0;

  std::size_t count(SurfaceFaultKind kind) const;
};

/// Look the surface over. Throws for one of no quads, a quad's node that is not there, or a coordinate that is not a number.
SurfaceReport look_over(const Surface & surface);

/// How far from the shape its nodes are, at most.
libMesh::Real off_shape(const Surface & surface, const Shape & shape);

/// What is on the other side of a quad's edge: the quad, and the edge's number there. Edge e of a quad goes from its node e to node e + 1.
struct Across
{
  std::size_t quad;
  unsigned int edge;
};
/// By quad and edge. Throws, naming the edge, for a surface that is not closed, or whose quads do not all face one way.
std::vector<std::array<Across, 4>> neighbours(const Surface & surface);

/// The area of each quad's bilinear patch, by its value in the middle and at the corners, which is of fourth order.
std::vector<libMesh::Real> areas(const Surface & surface);

} // namespace meshgen

#endif
