// Curves in the plane made of lines, arcs and splines, known exactly between the mesh's nodes: a body's outline, and the
// surface around it. Places on them are arc lengths. Points and directions are complex numbers, x + iy.
//
// An outline goes clockwise about the body, so that the fluid is on its left: outward is a quarter turn to the left of along.
// It is closed, or it is the upper half of a body that is symmetric about y = 0, from one end on that line to the other, or it
// is open: a wall that closed() is still to close.

#ifndef MESHGEN_OUTLINE_H
#define MESHGEN_OUTLINE_H

#include "interpolate.h"

#include "libmesh/libmesh_common.h"

#include <complex>
#include <memory>
#include <vector>

namespace meshgen
{

using Complex = std::complex<libMesh::Real>;

/// the part of b square to a, times a's length; positive where b is to a's left
inline libMesh::Real cross(Complex a, Complex b) { return (std::conj(a) * b).imag(); }
inline libMesh::Real dot(Complex a, Complex b) { return (std::conj(a) * b).real(); }

/// One smooth piece of a curve, by arc length from its start.
class Piece
{
public:
  using Real = libMesh::Real;
  virtual ~Piece() = default;
  virtual Real length() const = 0;
  virtual Complex at(Real s) const = 0;
  virtual Complex along(Real s) const = 0;  ///< the unit tangent
  virtual Real curvature(Real s) const = 0; ///< positive where it turns to the left
  virtual Real bend(Real s) const = 0;      ///< how the curvature changes with s
  /// The curve at a distance to the left. Throws where it would fold.
  virtual std::shared_ptr<const Piece> offset(Real distance) const = 0;
  /// The part of it between two arc lengths.
  virtual std::shared_ptr<const Piece> cut(Real from, Real to) const = 0;
  /// The arc length of its point nearest to z.
  virtual Real nearest(Complex z) const = 0;
};
using PiecePtr = std::shared_ptr<const Piece>;

PiecePtr line(Complex from, Complex to);
/// about a centre, from a point through an angle in radians, positive to the left
PiecePtr arc(Complex centre, Complex from, libMesh::Real turn);
/// the spline through points in order. An end marked mirrored goes on as its mirror image about y = 0.
PiecePtr curve(const std::vector<Complex> & points, bool first_mirrored = false, bool last_mirrored = false);
/// the smooth closed spline through points in order, the first not repeated
PiecePtr closed_curve(const std::vector<Complex> & points);

/// Which side of a joint is meant, where the two differ.
enum class Side
{
  before,
  after
};

class Outline
{
public:
  using Real = libMesh::Real;

  enum class Kind
  {
    open,   ///< a wall whose ends are neither joined nor on the line of symmetry
    half,   ///< from one point of y = 0 to another, its mirror image below
    closed, ///< its last point is its first
  };

  /// Pieces end to end, to 1e-9 of the whole length. Ends on y = 0 make it a half; ends that meet, closed.
  explicit Outline(std::vector<PiecePtr> pieces);

  Kind kind() const { return what; }
  Real length() const { return starts.back(); }

  /// At an arc length; round and round a closed outline.
  Complex at(Real s) const;
  Complex along(Real s, Side side = Side::after) const;
  Complex outward(Real s, Side side = Side::after) const { return Complex(0, 1) * along(s, side); }
  Real curvature(Real s, Side side = Side::after) const;
  Real bend(Real s, Side side = Side::after) const;

  /// Where two pieces meet and the curve is not smooth, a closed outline's own start included.
  struct Joint
  {
    Real at;
    Real turn; ///< of the direction, in radians, positive to the left; 0 where only the curvature jumps
  };
  const std::vector<Joint> & joints() const { return breaks; }

  /// Where the fluid's angle is not half a turn. At the end of a half, the angle and its mirror image.
  struct Corner
  {
    Real at;
    Real angle;         ///< that the fluid fills, in radians: under pi in a compression corner
    Complex downstream; ///< the direction in which the wall leaves; at the last end, in which the mirror image does
  };
  const std::vector<Corner> & corners() const { return turns; }

  /// The arc length of the point nearest to z.
  Real nearest(Complex z) const;

  /// The arc length, from `from` to `to`, at which the curve is at this x: one place, or it throws. A body is often at one x twice, above
  /// and below its nose: the two arc lengths say which part is meant.
  Real at_x(Real x, Real from, Real to) const;
  Real at_x(Real x) const { return at_x(x, 0, length()); }

  const std::vector<PiecePtr> & pieces() const { return parts; }

private:
  struct Place
  {
    std::size_t piece;
    Real s;
  };
  Place find(Real s, Side side) const;

  std::vector<PiecePtr> parts;
  std::vector<Real> starts; ///< of each piece, and the whole length
  Kind what = Kind::open;
  std::vector<Joint> breaks;
  std::vector<Corner> turns;
};

/// An open wall made into a body: carried straight on at its open ends by `extension` along its own tangents, and closed by a round
/// cap. Places on the wall keep their arc lengths. If the wall starts on y = 0 its last end is extended, the body is a half,
/// and the cap comes back to it; otherwise both ends are extended, one of them further unless they are mirror images of each other
/// in some line, so that one circle touches both.
Outline close_body(const Outline & wall, libMesh::Real extension);

/// A wall made into a body that is its own mirror image about the plane x = where the wall starts, so that a field about it has that
/// plane for one of its lines. The wall runs away from the plane, is carried straight on by `extension` at its last end, turns back
/// round an arc and passes below its own start by `extension` too. Places on the wall keep their arc lengths. A surface around such a
/// body is made the same way, with a longer extension; it may leave the plane aslant.
Outline mirror_body(const Outline & wall, libMesh::Real extension);

/// The curve at a distance outside an outline: round at its convex corners, cut where its pieces cross at the others. Throws if
/// any of it would be nearer to the outline than that.
Outline offset(const Outline & outline, libMesh::Real distance);

/// The same curve with its compression corners, those that point at the body, rounded on the far side: by arcs of `radius`, or of
/// the largest half, quarter ... of it for which there is room. The rounded curve is nowhere nearer to the body.
Outline round_off(const Outline & around, libMesh::Real radius);

} // namespace meshgen

#endif
