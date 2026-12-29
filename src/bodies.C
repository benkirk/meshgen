#include "bodies.h"

#include <cmath>
#include <stdexcept>

namespace meshgen
{

using libMesh::Real;

namespace
{

constexpr Real pi = 3.14159265358979323846;

/// On an ellipse of half height 1 about the origin, the angle from its nose, by its parameter, at which it slopes so many degrees
Real angle(Real ratio, Real slope) { return std::atan2(Real(1), ratio * std::tan(slope * pi / 180)); }
Complex on(Real ratio, Real t) { return {-ratio * std::cos(t), std::sin(t)}; }

/// A part of an ellipse, through so many points of it that the spline is off by less than 1e-11 of its height
PiecePtr part(Complex centre, Real height, Real ratio, Real from, Real to, bool nose)
{
  const int n = 600;
  std::vector<Complex> p;
  for (int k = 0; k <= n; ++k)
    p.push_back(centre + height * on(ratio, from + (to - from) * k / n));
  if (nose)
    p.front().imag(0);
  return curve(p, nose);
}

} // namespace

Complex StackedEllipses::corner() const { return first + on(first, angle(first, slope)); }
Complex StackedEllipses::centre() const { return corner() - height * on(second, angle(second, slope + turn)); }

Outline StackedEllipses::wall() const
{
  if (!(first > 0) || !(second > 0) || !(height > 0) || !(flat > 0) || !(slope > 0) || !(turn > 0) || !(slope + turn < 90))
    throw std::invalid_argument("stacked ellipses: lengths above 0, and a wall that turns up at the corner by less than to the vertical");
  const Complex top = centre() + Complex(0, height);
  return Outline({part(first, 1, first, 0, angle(first, slope), true), part(centre(), height, second, angle(second, slope + turn), pi / 2, false),
                  line(top, top + flat)});
}

} // namespace meshgen
