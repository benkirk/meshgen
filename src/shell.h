// The region between a body and the surface around it, and the field in it: 0 on the body, 1 on that surface.
//
// The field is solved on a throwaway mesh of straight columns whose places are known exactly between its nodes. So a line is
// traced on the true wall, in exact geometry, and only the field is interpolated: the angle from the column to the field's
// direction, and the field itself. The mesh is finer toward the body's corners; how fine does not depend on the mesh asked for.

#ifndef MESHGEN_SHELL_H
#define MESHGEN_SHELL_H

#include "lines.h"
#include "outline.h"

#include "libmesh/parallel.h"

#include <array>
#include <vector>

namespace meshgen
{

/// The throwaway mesh, counted in nodes: a QUAD9 has two spacings each way.
struct FieldSize
{
  /// Node spacings along the body, those toward its corners not counted: half are shared out by arc length, and half by how
  /// much the wall turns.
  unsigned int across = 192;
  unsigned int up = 128;        ///< and up a column; even
  libMesh::Real first = 1e-5;   ///< the first, over the column's length
  libMesh::Real corner = 1e-3;  ///< the spacing at a corner, over that elsewhere
  libMesh::Real growth = 1.1;   ///< the largest ratio between neighbouring spacings on the way from one to the other
  unsigned int seed = 12;       ///< lines leave a corner by its own field up to so many of its spacings
};

/// Which point of the surface around a body each point of the body is joined to: where the normal comes out, made to go steadily
/// forward and, where either curve has a joint, smoothed over a stretch of wall as long as the gap is wide.
class Pairing
{
public:
  Pairing(const Outline & body, const Outline & around);
  libMesh::Real operator()(libMesh::Real foot) const;
  libMesh::Real slope(libMesh::Real foot) const;

private:
  Cubic<libMesh::Real> far;
  libMesh::Real length, turn; ///< of the body and of the surface around it
  bool closed;
};

class Shell : public Chart
{
public:
  Shell(const libMesh::Parallel::Communicator & comm, const Outline & body, const Outline & around, const FieldSize & size);

  Here here(Real foot, Real up) const override;
  Real top() const override { return rows - 1; }

  /// The field's normal derivative at the wall, and that one's derivative along the wall. Not to be had at a corner.
  Real strength(Real foot) const;
  Real strength_slope(Real foot) const;

  /// The conjugate function on the wall, to a constant: it does not change along a line, and has the field's own scale. It is
  /// the strength's integral.
  Real conjugate(Real foot) const;

  /// The distance between the field's nodes along the wall.
  Real spacing(Real foot) const;

  /// The place in the chart of a point, `foot` being a guess at whose column it is on.
  std::array<Real, 2> find(Complex point, Real foot) const;

  /// The whole line from a place on the wall, by the start that belongs there.
  Line line(Real foot, const Tracing & how) const;

  const Outline & wall() const { return body; }
  const Outline & surface() const { return around; }
  std::size_t nodes() const { return turned.size(); }

private:
  struct Stencil
  {
    std::array<int, 4> node;       ///< among the feet, with mirror images and turns beyond the ends
    std::array<Real, 4> weight, slope;
    std::array<Real, 4> sign;      ///< -1 for a mirror image, of what is odd there
  };
  Stencil stencil(Real foot) const;
  Real height(Real up) const { return std::expm1(rate * up) / std::expm1(rate * (rows - 1)); }
  /// A foot brought to within one turn of the first column's, and how many turns that took
  std::pair<Real, Real> wrap(Real foot) const;
  Real charge(Real from, Real to) const;
  void straight(Real foot, Real up, Here & h) const;

  Outline body, around;
  Pairing pairing;
  Real origin = 0;                      ///< the first column's foot: for a closed body its last joint, less a turn
  std::vector<Real> feet;               ///< of the columns
  std::vector<unsigned int> breaks;     ///< columns the interpolation does not cross, in order
  int columns = 0, rows = 0;
  Real rate = 0;                        ///< a layer's height grows by exp(rate)
  unsigned int seed;
  std::vector<Real> turned, phi;        ///< at the nodes: the field's direction from the column's, in radians; the field
  std::vector<Real> pull;               ///< the strength at the wall's nodes
  std::vector<Real> flux;               ///< the conjugate function there, and after the last of a closed body
};

} // namespace meshgen

#endif
