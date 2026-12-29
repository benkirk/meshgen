#include "front.h"

#include <cmath>
#include <stdexcept>

namespace meshgen
{

using libMesh::Real;

Front::Front(const std::vector<Complex> & points, Real start, bool round) : root(round)
{
  if (points.size() < 3)
    throw std::invalid_argument("the front takes three points or more");
  std::vector<Real> t{0}, h{0};
  Real before = start;
  for (const auto & p : points)
    {
      if (!(p.real() > before))
        throw std::invalid_argument("the front's points go downstream from its foremost one: x = " + std::to_string(p.real()) + " does not");
      before = p.real();
      t.push_back(root ? std::sqrt(p.real() - start) : p.real() - start), h.push_back(p.imag());
    }
  const Complex end = points.back(), other = points[points.size() - 3];
  last = end.real() - start, high = end.imag();
  slope = (high - other.imag()) / (end.real() - other.real());
  curve = steady(t, h);
}

Real Front::operator()(Real behind) const
{
  return behind <= 0 ? 0 : behind > last ? high + slope * (behind - last) : curve(root ? std::sqrt(behind) : behind);
}

} // namespace meshgen
