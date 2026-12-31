#include "lines.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <sstream>
#include <stdexcept>

namespace meshgen
{

using libMesh::Real;

namespace
{

constexpr Real pi = 3.14159265358979323846;
constexpr Complex I(0, 1);

[[noreturn]] void stop(const char * why, Complex at)
{
  std::ostringstream text;
  text << "the trace stopped at (" << at.real() << ", " << at.imag() << "): " << why;
  throw std::runtime_error(text.str());
}

/// The cubic through four neighbours of `near` in a table, at x. Before the second place, where a line has left its wall by one step and
/// the next few are close behind it, small errors there would swing a cubic about: then the parabola through one twice as far.
Real between(const std::vector<Real> & xs, const std::vector<Real> & ys, std::size_t near, Real x)
{
  const std::size_t n = xs.size(), m = std::min<std::size_t>(4, n), start = std::min(near > 0 ? near - 1 : 0, n - m);
  if (near == 0 && n > 3 && xs[2] - xs[1] < (xs[1] - xs[0]) / 2)
    {
      std::size_t far = 3;
      while (far + 1 < n && xs[far] - xs[0] < 2 * (xs[1] - xs[0]))
        ++far;
      const Real a = xs[1] - xs[0], b = xs[far] - xs[0], u = x - xs[0], p = (ys[1] - ys[0]) / a, q = (ys[far] - ys[0]) / b;
      return ys[0] + u * (p + (q - p) * (u - a) / (b - a));
    }
  Real sum = 0;
  for (std::size_t a = start; a < start + m; ++a)
    {
      Real w = 1;
      for (std::size_t b = start; b < start + m; ++b)
        if (b != a)
          w *= (x - xs[b]) / (xs[a] - xs[b]);
      sum += w * ys[a];
    }
  return sum;
}

Real size(Complex z) { return std::abs(z); }
Real size(const libMesh::Point & x) { return x.norm(); }

} // namespace

template <class T>
void Curve<T>::add(Real distance, T at, T way, Real phi)
{
  if (!s.empty() && !(distance > s.back()))
    throw std::invalid_argument("a line's points go on from its last");
  s.push_back(distance), points.push_back(at), along.push_back(way), field.push_back(phi);
}

template <class T>
std::size_t Curve<T>::piece(const std::vector<Real> & in, Real value) const
{
  if (in.size() < 2)
    throw std::invalid_argument("a line of one point");
  return std::upper_bound(in.begin() + 1, in.end() - 1, value) - in.begin() - 1;
}

template <class T>
T Curve<T>::at(Real distance) const
{
  const std::size_t k = piece(s, distance);
  const Real h = s[k + 1] - s[k], u = std::clamp((distance - s[k]) / h, Real(0), Real(1)), v = 1 - u;
  // Hermite's cubic, written from the nearer end so that a point kept is a point returned
  const T chord = points[k + 1] - points[k];
  const T bends = (along[k] * v - along[k + 1] * u) * (u * v * h);
  return u <= 0.5 ? points[k] + chord * (u * u * (3 - 2 * u)) + bends : points[k + 1] - chord * (v * v * (3 - 2 * v)) + bends;
}

template <class T>
T Curve<T>::way(Real distance) const
{
  const std::size_t k = piece(s, distance);
  const Real h = s[k + 1] - s[k], u = std::clamp((distance - s[k]) / h, Real(0), Real(1)), v = 1 - u;
  if (u == 0 || u == 1)
    return u == 0 ? along[k] : along[k + 1];
  const T slope = (points[k + 1] - points[k]) / h * (6 * u * v) + along[k] * (v * (1 - 3 * u)) + along[k + 1] * (u * (1 - 3 * v));
  return slope / size(slope);
}

template <class T>
Real Curve<T>::phi(Real distance) const { return between(s, field, piece(s, distance), distance); }

template <class T>
Real Curve<T>::distance(Real value) const
{
  if (value <= field.front())
    return 0;
  if (value >= field.back())
    return length();
  const std::size_t k = piece(field, value);
  if (value == field[k])
    return s[k];
  Real a = s[k], b = s[k + 1], fa = field[k] - value, fb = field[k + 1] - value;
  for (int turn = 0; turn < 200 && b - a > 1e-15 * b; ++turn)
    {
      const Real c = turn % 3 == 2 ? (a + b) / 2 : std::clamp(a - fa * (b - a) / (fb - fa), a, b),
                 fc = between(s, field, k, c) - value;
      if (fc == 0)
        return c;
      (fc < 0 ? a : b) = c;
      (fc < 0 ? fa : fb) = fc;
    }
  return (a + b) / 2;
}

template class Curve<Complex>;
template class Curve<libMesh::Point>;

void trace(const Chart & chart, Real foot, Real up, Line & line, const Tracing & how)
{
  using State = std::array<Real, 2>; // the foot, and the arc length
  Chart::Here here;
  const auto rate = [&](Real eta, const State & y) -> State {
    here = chart.here(y[0], eta);
    const Real climb = cross(here.across, here.along);
    // the angle between the line and the levels of `up`: at a tenth of a degree there is no going on
    if (!(climb > 2e-3 * std::abs(here.across)))
      stop(std::isfinite(climb) ? "the field's line does not lead away from the body here" : "the field has no direction here",
           here.at);
    const Real slide = -cross(here.rise, here.along) / climb;
    return {slide, std::abs(here.across * slide + here.rise)};
  };
  // Dormand and Prince's pair, orders 5 and 4
  static constexpr Real c[7] = {0, 1. / 5, 3. / 10, 4. / 5, 8. / 9, 1, 1};
  static constexpr Real a[7][6] = {{},
                                   {1. / 5},
                                   {3. / 40, 9. / 40},
                                   {44. / 45, -56. / 15, 32. / 9},
                                   {19372. / 6561, -25360. / 2187, 64448. / 6561, -212. / 729},
                                   {9017. / 3168, -355. / 33, 46732. / 5247, 49. / 176, -5103. / 18656},
                                   {35. / 384, 0, 500. / 1113, 125. / 192, -2187. / 6784, 11. / 84}};
  static constexpr Real e[7] = {71. / 57600, 0, -71. / 16695, 71. / 1920, -17253. / 339200, 22. / 525, -1. / 40};

  const Real top = chart.top(), low = 1e-12 * top;
  State y{foot, line.s.empty() ? 0 : line.length()};
  std::array<State, 7> k;
  k[0] = rate(up, y);
  if (line.s.empty())
    line.add(0, here.at, here.along, here.phi);
  Real h = how.step;
  while (up < top - low)
    {
      // each step ends at a layer or before it: the field's cells change there
      const Real layer = std::min(std::floor(up + low) + 1, top);
      Real step = std::min({h, how.step, layer - up});
      if (layer - up - step < 0.05 * step)
        step = layer - up;
      State z{};
      for (int m = 1; m < 7; ++m)
        {
          for (int d = 0; d < 2; ++d)
            {
              z[d] = y[d];
              for (int n = 0; n < m; ++n)
                z[d] += step * a[m][n] * k[n][d];
            }
          k[m] = rate(up + c[m] * step, z);
        }
      State off{};
      for (int d = 0; d < 2; ++d)
        for (int n = 0; n < 7; ++n)
          off[d] += step * e[n] * k[n][d];
      const Real error = std::hypot(off[0] * std::abs(here.across), off[1]),
                 allowed = std::max(how.tolerance * step / top, 1e-15 * std::abs(here.at));
      const Real change = error > 0 ? std::clamp(0.9 * std::pow(allowed / error, 0.25), 0.2, 4.) : 4;
      if (error > allowed && step > 1e-9 * top)
        {
          h = step * std::min(change, Real(0.9));
          continue;
        }
      up = layer - up - step <= low ? layer : up + step;
      y = z;
      k[0] = k[6];
      if (up == layer)
        k[0] = rate(up, y);
      line.add(y[1], here.at, here.along, here.phi);
      h = step * change;
    }
}

Complex leave_wall(const Outline & wall, Real foot, Real strength, Real strength_slope, Real height, Line & line)
{
  const Complex at = wall.at(foot), t = wall.along(foot), n = I * t;
  const Real k = wall.curvature(foot), g = strength_slope / strength, b = wall.bend(foot), h = height,
             turned = g * h + b / 2 * h * h;
  const Complex to = at + n * (h - g * g * h * h * h / 6) + t * (g / 2 * h * h + b / 6 * h * h * h);
  line.add(0, at, n, 0);
  line.add(h, to, n * std::polar(Real(1), -turned), strength * h * (1 + k * h / 2));
  return to;
}

Complex leave_corner(const Outline & wall, const Outline::Corner & corner, Real from, Real reach, Line & line)
{
  const Real lam = pi / corner.angle, d = std::abs(from);
  const Complex other = std::polar(Real(1), corner.angle); // the upstream wall, in the frame of the downstream one
  if (!(d < reach))
    throw std::invalid_argument("a line leaves a corner from within the corner's reach");
  if (d == 0)
    {
      const Complex at = wall.at(corner.at), way = corner.downstream * std::polar(Real(1), corner.angle / 2);
      line.add(0, at, way, 0);
      for (int k = 60; k >= 0; --k)
        {
          const Real r = reach * std::pow(Real(1.2), -k);
          line.add(r, at + way * r, way, std::pow(r, lam));
        }
      return line.points.back();
    }
  // the wedge is laid on the wall at the line's own foot, which may be a little off the corner's straight sides
  const Complex at = wall.at(corner.at + from), t = wall.along(corner.at + from, from > 0 ? Side::after : Side::before);
  const auto lay = [&](Complex z, Complex way, Real s, Real phi) {
    if (from > 0)
      line.add(s, at + t * (z - d), t * way, phi);
    else
      {
        const Complex frame = -t / other;
        line.add(s, at + frame * other * (std::conj(z) - d), frame * other * std::conj(way), phi);
      }
  };
  // On the line Re w is constant: w = p (1 + i sinh u). With u the size of w grows evenly in its logarithm.
  const Real p = std::pow(d, lam), end = std::acosh(std::pow(reach / d, lam));
  const int n = std::max(2, int(std::ceil(end / 0.1)));
  const auto speed = [&](Real u) { return std::pow(p * std::cosh(u), 1 / lam) / lam; };
  lay(d, I, 0, 0);
  Real s = 0;
  for (int k = 1; k <= n; ++k)
    {
      const Real h = end / n, u = k * h, m = u - h / 2, g = h / 2 * std::sqrt(Real(0.6));
      s += h / 18 * (5 * speed(m - g) + 8 * speed(m) + 5 * speed(m + g));
      const Complex w = p * Complex(1, std::sinh(u)),
                    z = std::polar(std::pow(std::abs(w), 1 / lam), std::arg(w) / lam);
      lay(z, I * std::polar(Real(1), -(lam - 1) * std::arg(z)), s, w.imag());
    }
  return line.points.back();
}

void scale_field(Line & line, Real last)
{
  const Real by = last / line.field.back();
  for (auto & f : line.field)
    f *= by;
}

} // namespace meshgen
