// A shock's front that was measured at some points, or found in a flow, as a curve that a mesh can follow.

#ifndef MESHGEN_FRONT_H
#define MESHGEN_FRONT_H

#include "interpolate.h"
#include "outline.h"

#include <cmath>
#include <stdexcept>
#include <vector>

namespace meshgen
{

/// The front's height by the distance behind its foremost point, where it is 0: through the points, never above or below the two that a
/// place is between, and past the last one straight on, along the slope from the last but two to the last.
class Front
{
public:
  using Real = libMesh::Real;

  /// `points`, three or more: x and the height there, going downstream from the foremost point's x, `start`. `round`: the front is
  /// drawn by the root of the distance, so that it is round where it starts, as it is ahead of a blunt nose.
  Front(const std::vector<Complex> & points, Real start = 0, bool round = false);
  Real operator()(Real behind) const;

private:
  bool root;
  Real last, high, slope;
  Cubic<Real> curve;
};

/// The curve whose height is `height` at the distance behind x = `from`, to x = `to`, through 401 points that are closest at its start.
/// `on_axis`: it starts on y = 0, and goes on there as its mirror image. A template, so that it is compiled into its caller: called through
/// a function its sums round otherwise in the last digit, and meshes made before would differ there.
template <class Height>
Outline drawn(const Height & height, libMesh::Real from, libMesh::Real to, bool on_axis)
{
  if (!(to > from))
    throw std::invalid_argument("a front is drawn downstream");
  std::vector<Complex> z;
  for (int k = 0; k <= 400; ++k)
    {
      const libMesh::Real x = (to - from) * std::pow(k / 400., 2);
      z.push_back({from + x, height(x)});
    }
  return Outline({curve(z, on_axis)});
}

} // namespace meshgen

#endif
