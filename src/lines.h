// The lines of a field: traced through it from the wall with error control, and kept as curves.

#ifndef MESHGEN_LINES_H
#define MESHGEN_LINES_H

#include "outline.h"

#include "libmesh/point.h"

#include <functional>
#include <vector>

namespace meshgen
{

/// A region between a wall and the surface around it, in two coordinates: `foot`, an arc length on the wall, and `up`, from 0 on
/// the wall to top() on the surface around it. A line is traced in these, so that no point of the plane has to be looked for.
class Chart
{
public:
  using Real = libMesh::Real;
  virtual ~Chart() = default;

  struct Here
  {
    Complex at;            ///< the point
    Complex across, rise;  ///< its derivatives by foot and by up
    Complex along;         ///< the field's direction there, a unit vector
    Real phi = 0;          ///< the field
  };
  virtual Here here(Real foot, Real up) const = 0;
  virtual Real top() const = 0;
};

/// A curve by its arc length from the wall, through points kept with their directions and the field there. T is a point: a Complex in the plane, a libMesh::Point in space.
template <class T>
class Curve
{
public:
  using Real = libMesh::Real;

  void add(Real s, T at, T along, Real phi);

  Real length() const { return s.back(); }
  T at(Real distance) const;
  T way(Real distance) const; ///< the direction there, a unit vector
  Real phi(Real distance) const;
  /// Where on it the field has a value; the field grows along a line.
  Real distance(Real phi) const;

  std::vector<Real> s, field;
  std::vector<T> points, along;

private:
  std::size_t piece(const std::vector<Real> & in, Real value) const;
};

using Line = Curve<Complex>;

struct Tracing
{
  libMesh::Real tolerance = 1e-9; ///< how far a line may be off at its end by the tracing alone, a length
  libMesh::Real step = 0.5;       ///< the longest step, in `up`
};

/// Trace from a place in the chart to its top, adding to `line`, which ends there already or is empty. Throws, saying where, if
/// the field's direction is lost or does not lead up.
void trace(const Chart & chart, libMesh::Real foot, libMesh::Real up, Line & line, const Tracing & how);

/// What a line does just off a smooth wall: it leaves along the normal and at an arc length h has turned from it, toward the
/// wall's own direction, by (strength'/strength) h + (curvature'/2) h^2, where a prime is a derivative along the wall and a
/// curvature to the left is positive. Adds to an empty `line` its start, up to a height that is small beside the wall's radius.
/// Returns the point reached.
Complex leave_wall(const Outline & wall, libMesh::Real foot, libMesh::Real strength, libMesh::Real strength_slope,
                   libMesh::Real height, Line & line);

/// The line that leaves a wall at a small distance from a corner, up to the distance `reach` from the corner, by the corner's own
/// field, Im z^(pi / angle). `from` is the arc length from the corner, negative upstream of it, 0 for the corner's own line, which
/// halves the angle. The field is given with a scale of 1 and is put right by scale_field().
Complex leave_corner(const Outline & wall, const Outline::Corner & corner, libMesh::Real from, libMesh::Real reach, Line & line);

/// Multiply the field on a line, so that its last value is as given.
void scale_field(Line & line, libMesh::Real last);

} // namespace meshgen

#endif
