// Laplace's equation in the plane outside closed outlines, by sources on the outlines alone: no volume mesh.
//
// The outline is made of straight panels between its vertices. The source strength is continuous and linear along each
// panel, and the field takes its given value at every vertex. The integrals are exact. Constant strengths are not
// offered: near the wall their direction converges at first order only (experiments/a1-exact-fields/REPORT.md).

#ifndef MESHGEN_PANELS_H
#define MESHGEN_PANELS_H

#include "libmesh/libmesh_common.h"
#include "libmesh/point.h"
#include "libmesh/vector_value.h"

#include <complex>
#include <vector>

namespace meshgen
{

class Panels
{
public:
  struct Outline
  {
    std::vector<libMesh::Point> vertices; ///< in order, either way round; the last joins the first
    libMesh::Real value = 0;              ///< the field on it
  };

  /// `net` is the total source: a body alone takes one of its own, and the field far away is net ln r and a constant.
  /// Between a body and a surface around it the total is 0.
  Panels(const std::vector<Outline> & outlines, libMesh::Real net);

  libMesh::Real value(const libMesh::Point & p) const;

  /// The gradient at a point off the outlines.
  libMesh::RealGradient gradient(const libMesh::Point & p) const;

private:
  using Complex = std::complex<libMesh::Real>;

  struct Panel
  {
    Complex start, along;   ///< its first vertex, and the unit vector to its last
    libMesh::Real length;
    std::size_t from, to;   ///< the numbers of its vertices
  };

  /// What unit strengths at the panel's two vertices give at z
  struct Pair
  {
    libMesh::Real from, to;
  };
  static Pair potential(const Panel & panel, Complex z);

  std::vector<Panel> panels;
  std::vector<libMesh::Real> strength; ///< at the vertices
  libMesh::Real constant = 0;
};

} // namespace meshgen

#endif
