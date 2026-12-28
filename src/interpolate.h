// Curves through given values: a cubic spline, and a cubic that is monotone where the values are.

#ifndef MESHGEN_INTERPOLATE_H
#define MESHGEN_INTERPOLATE_H

#include "libmesh/libmesh_common.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace meshgen
{

/// Values y at increasing places x, with a slope at each: a cubic between neighbours. T is a number, real or complex.
template <class T>
class Cubic
{
public:
  using Real = libMesh::Real;

  Cubic() = default;
  Cubic(std::vector<Real> places, std::vector<T> values, std::vector<T> slopes)
    : x(std::move(places)), y(std::move(values)), d(std::move(slopes))
  {
    if (x.size() < 2 || y.size() != x.size() || d.size() != x.size())
      throw std::invalid_argument("a cubic needs two places or more, with a value and a slope at each");
    for (std::size_t k = 1; k < x.size(); ++k)
      if (!(x[k] > x[k - 1]))
        throw std::invalid_argument("a cubic's places must increase");
  }

  T operator()(Real at) const { return part(at, 0); }
  T slope(Real at) const { return part(at, 1); }
  T second(Real at) const { return part(at, 2); }
  T third(Real at) const { return part(at, 3); }
  const std::vector<Real> & places() const { return x; }
  const std::vector<T> & values() const { return y; }

private:
  /// The n-th derivative. Beyond the ends the end cubic goes on.
  T part(Real at, int n) const
  {
    const auto after = std::upper_bound(x.begin() + 1, x.end() - 1, at);
    const std::size_t k = after - x.begin() - 1;
    const Real h = x[k + 1] - x[k], u = at - x[k];
    const T chord = (y[k + 1] - y[k]) / h, c3 = (d[k] + d[k + 1] - chord * Real(2)) / (h * h),
            c2 = (chord - d[k]) / h - c3 * h;
    switch (n)
      {
      case 0:
        // from the nearer end, so that a value given is a value returned
        if (u <= h / 2)
          return y[k] + (d[k] + (c2 + c3 * u) * u) * u;
        {
          const Real v = u - h;
          const T e2 = c2 + c3 * (3 * h);
          return y[k + 1] + (d[k + 1] + (e2 + c3 * v) * v) * v;
        }
      case 1:
        return d[k] + (c2 * Real(2) + c3 * (3 * u)) * u;
      case 2:
        return c2 * Real(2) + c3 * (6 * u);
      default:
        return c3 * Real(6);
      }
  }

  std::vector<Real> x;
  std::vector<T> y, d;
};

/// The cubic spline: two continuous derivatives, three at the places next to the ends.
template <class T>
Cubic<T> spline(std::vector<libMesh::Real> x, std::vector<T> y)
{
  using libMesh::Real;
  const std::size_t n = x.size();
  if (n < 4 || y.size() != n)
    throw std::invalid_argument("a spline needs four places or more, with a value at each");
  const auto h = [&](std::size_t k) { return x[k + 1] - x[k]; };
  const auto m = [&](std::size_t k) { return (y[k + 1] - y[k]) / h(k); };
  // for the slopes: below[k] d[k-1] + on[k] d[k] + above[k] d[k+1] = d[k]
  std::vector<Real> below(n), on(n), above(n);
  std::vector<T> d(n);
  const Real first = x[2] - x[0], last = x[n - 1] - x[n - 3];
  on[0] = h(1), above[0] = first;
  d[0] = (m(0) * ((h(0) + 2 * first) * h(1)) + m(1) * (h(0) * h(0))) / first;
  for (std::size_t k = 1; k + 1 < n; ++k)
    {
      below[k] = h(k), on[k] = 2 * (h(k - 1) + h(k)), above[k] = h(k - 1);
      d[k] = (m(k - 1) * h(k) + m(k) * h(k - 1)) * Real(3);
    }
  below[n - 1] = last, on[n - 1] = h(n - 3);
  d[n - 1] = (m(n - 3) * (h(n - 2) * h(n - 2)) + m(n - 2) * ((2 * last + h(n - 2)) * h(n - 3))) / last;
  for (std::size_t k = 1; k < n; ++k)
    {
      const Real f = below[k] / on[k - 1];
      on[k] -= f * above[k - 1];
      d[k] -= d[k - 1] * f;
    }
  d[n - 1] /= on[n - 1];
  for (std::size_t k = n - 1; k-- > 0;)
    d[k] = (d[k] - d[k + 1] * above[k]) / on[k];
  return Cubic<T>(std::move(x), std::move(y), std::move(d));
}

/// The cubic of Fritsch and Butland: one continuous derivative, and never above or below the two values it is between. `level`:
/// with no slope at its ends, so that it goes on as a constant or as its mirror image.
inline Cubic<libMesh::Real> steady(std::vector<libMesh::Real> x, std::vector<libMesh::Real> y, bool level = false)
{
  using libMesh::Real;
  const std::size_t n = x.size();
  if (n < 2 || y.size() != n)
    throw std::invalid_argument("a curve needs two places or more, with a value at each");
  std::vector<Real> h, m, d(n);
  for (std::size_t k = 0; k + 1 < n; ++k)
    h.push_back(x[k + 1] - x[k]), m.push_back((y[k + 1] - y[k]) / h[k]);
  const auto end = [](Real h0, Real h1, Real m0, Real m1) {
    const Real d0 = ((2 * h0 + h1) * m0 - h0 * m1) / (h0 + h1);
    if (d0 * m0 <= 0)
      return Real(0);
    return m0 * m1 <= 0 && std::abs(d0) > 3 * std::abs(m0) ? 3 * m0 : d0;
  };
  if (n == 2)
    d = {m[0], m[0]};
  else
    {
      for (std::size_t k = 1; k + 1 < n; ++k)
        if (m[k - 1] * m[k] > 0)
          {
            const Real a = 2 * h[k] + h[k - 1], b = h[k] + 2 * h[k - 1];
            d[k] = (a + b) / (a / m[k - 1] + b / m[k]);
          }
      d[0] = end(h[0], h[1], m[0], m[1]);
      d[n - 1] = end(h[n - 2], h[n - 3], m[n - 2], m[n - 3]);
    }
  if (level)
    d.front() = d.back() = 0;
  return Cubic<Real>(std::move(x), std::move(y), std::move(d));
}

/// 0 up to 0 and 1 from 1, with no slope at either.
inline libMesh::Real ramp(libMesh::Real x)
{
  x = std::clamp(x, libMesh::Real(0), libMesh::Real(1));
  return x * x * (3 - 2 * x);
}

} // namespace meshgen

#endif
