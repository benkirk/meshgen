#include "competitors.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace meshgen
{

using libMesh::Real;

namespace
{

/// How far from a point, in a direction, the surface around the body is
Real gap(const Outline & around, Complex from, Complex way, Real guess)
{
  const auto outside = [&](Real s) {
    const Complex z = from + way * s;
    const Real n = around.nearest(z);
    return dot(around.outward(n), z - around.at(n));
  };
  Real a = 0, b = guess;
  for (int turn = 0; outside(b) < 0; ++turn, a = b, b *= 1.5)
    if (turn > 40)
      throw std::invalid_argument("a column does not reach the surface around the body");
  for (int turn = 0; turn < 60 && b - a > 1e-15 * b; ++turn)
    {
      const Real c = (a + b) / 2;
      (outside(c) < 0 ? a : b) = c;
    }
  return (a + b) / 2;
}

/// The same, from a place on that surface that is close to where the ray meets it; `place` is brought there. Newton's method, and the
/// slow way where it fails, by a corner of the surface.
Real gap_near(const Outline & around, Complex from, Complex way, Real guess, Real & place)
{
  Real s = place;
  for (int turn = 0; turn < 12; ++turn)
    {
      const Complex z = around.at(s) - from;
      const Real by = cross(way, z) / cross(way, around.along(s));
      if (!std::isfinite(by))
        break;
      if (std::abs(by) < 1e-13 * around.length())
        {
          const Real away = dot(way, z);
          if (!(away > 0))
            break;
          place = s;
          return away;
        }
      s = std::clamp(s - by, Real(0), around.length());
    }
  const Real away = gap(around, from, way, guess);
  place = around.nearest(from + way * away);
  return away;
}

/// The direction in which a column leaves the wall: the normal, at a corner the line that halves the angle, on the axis the axis
Complex leaving(const Outline & wall, Real at)
{
  if (at == 0)
    return -1;
  for (const auto & c : wall.corners())
    if (std::abs(c.at - at) < 1e-9 * wall.length())
      return c.downstream * std::polar(Real(1), c.angle / 2);
  return wall.outward(at, at == wall.length() ? Side::before : Side::after);
}

void require(const Outline & wall, const Outline & around, const std::vector<Real> & nodes)
{
  if (wall.kind() != Outline::Kind::open || std::abs(wall.at(0).imag()) > 1e-9 * wall.length() || around.kind() != Outline::Kind::half)
    throw std::invalid_argument("these columns are for an open wall that starts on y = 0 and the half of a surface around it");
  if (nodes.size() < 3 || nodes.front() != 0 || nodes.back() != wall.length())
    throw std::invalid_argument("the wall's nodes go up from 0 to the wall's length");
}

} // namespace

std::vector<Line> straight_lines(const Outline & wall, const Outline & around, const std::vector<Real> & nodes)
{
  require(wall, around, nodes);
  const Real size = std::abs(around.at(0) - wall.at(0));
  std::vector<Real> from{0}, to{0};
  const auto match = [&](Real at) {
    const Complex z = wall.at(at), way = leaving(wall, at);
    from.push_back(at), to.push_back(around.nearest(z + way * gap(around, z, way, size)));
    if (!(to.back() > to[to.size() - 2]))
      throw std::invalid_argument("matched places on the surface around the body are not in order");
  };
  for (const auto & c : wall.corners())
    if (c.at > 0 && c.at < wall.length())
      match(c.at);
  match(wall.length());
  std::vector<Line> lines;
  std::size_t k = 0;
  for (const Real at : nodes)
    {
      while (k + 2 < from.size() && at > from[k + 1])
        ++k;
      const Complex a = wall.at(at), b = around.at(to[k] + (to[k + 1] - to[k]) * (at - from[k]) / (from[k + 1] - from[k]));
      Line l;
      l.add(0, a, (b - a) / std::abs(b - a), 0), l.add(std::abs(b - a), b, (b - a) / std::abs(b - a), 1);
      lines.push_back(std::move(l));
    }
  return lines;
}

std::vector<Line> smoothed_normals(const Outline & wall, const Outline & around, const std::vector<Real> & nodes, Real reach)
{
  require(wall, around, nodes);
  if (!(reach > 0))
    throw std::invalid_argument("smoothed normals need a reach above 0");
  const std::size_t n = nodes.size();
  std::vector<Complex> front, way;
  std::vector<Real> height(n, 0), left, place;
  std::vector<Line> lines(n);
  for (std::size_t i = 0; i < n; ++i)
    {
      front.push_back(wall.at(nodes[i])), way.push_back(leaving(wall, nodes[i]));
      left.push_back(gap(around, front[i], way[i], std::abs(around.at(0) - wall.at(0))));
      place.push_back(around.nearest(front[i] + way[i] * left[i]));
      lines[i].add(0, front[i], way[i], 0);
    }

  // the front's normals, their angles evened out over reach * height: (1 - w^2 d^2/ds^2) of the evened is the front's own, s along the
  // front. The first column keeps to the axis, and the last to the front's own normal
  const auto normals = [&](const std::vector<Complex> & p, const std::vector<Real> & h) {
    const Complex I(0, 1);
    std::vector<Real> ds(n - 1), high(n, 0), middle(n, 1), angle(n);
    for (std::size_t i = 0; i + 1 < n; ++i)
      ds[i] = std::abs(p[i + 1] - p[i]);
    Complex last = -1;
    angle[0] = std::arg(Complex(-1, 0));
    for (std::size_t i = 1; i < n; ++i)
      {
        // the two sides' directions, the nearer counting more: the tangent of the circle through the three
        const Complex before = I * (p[i] - p[i - 1]) / ds[i - 1];
        Complex own = before;
        if (i + 1 < n)
          own = I * (p[i + 1] - p[i]) / ds[i] * ds[i - 1] + before * ds[i];
        else if (n > 2) // the same circle, at its end
          own = before * before / std::polar(Real(1), std::arg(last));
        angle[i] = angle[i - 1] + std::arg(own / last), last = own;
      }
    for (std::size_t i = 1; i + 1 < n; ++i)
      {
        const Real w2 = std::pow(reach * h[i], 2), low = 2 * w2 / (ds[i - 1] * (ds[i - 1] + ds[i]));
        high[i] = 2 * w2 / (ds[i] * (ds[i - 1] + ds[i]));
        const Real f = low / middle[i - 1];
        middle[i] = 1 + low + high[i] - f * high[i - 1], angle[i] += f * angle[i - 1];
      }
    std::vector<Complex> d(n);
    for (std::size_t i = n; i-- > 0;)
      {
        if (i + 1 < n)
          angle[i] = (angle[i] + high[i] * angle[i + 1]) / middle[i];
        d[i] = i == 0 ? Complex(-1) : std::polar(Real(1), angle[i]);
      }
    return d;
  };

  // parts of the way: from well under the closest nodes' distance, each step a little longer than the last
  Real closest = wall.length();
  for (std::size_t i = 0; i + 1 < n; ++i)
    closest = std::min(closest, nodes[i + 1] - nodes[i]);
  std::vector<Real> parts{0};
  for (Real step = 0.05 * closest / *std::max_element(left.begin(), left.end()); parts.back() < 1; step = std::min(step * 1.05, Real(0.01)))
    parts.push_back(parts.back() + step);
  for (auto & p : parts)
    p /= parts.back();
  for (std::size_t k = 1; k < parts.size(); ++k)
    {
      const Real part = (parts[k] - parts[k - 1]) / (1 - parts[k - 1]);
      const bool last = k + 1 == parts.size();
      // a step by the directions here, then again by the mean of those here and there
      std::vector<Complex> to(n), there = way;
      std::vector<Real> up(n), by(n);
      for (const int pass : {0, 1})
        {
          for (std::size_t i = 0; i < n; ++i)
            {
              Complex d = pass == 0 ? way[i] : way[i] + there[i];
              d /= std::abs(d);
              by[i] = gap_near(around, front[i], d, left[i], place[i]) * (last ? 1 : part);
              to[i] = front[i] + d * by[i], up[i] = height[i] + by[i];
            }
          to[0].imag(0);
          there = normals(to, up);
        }
      for (std::size_t i = 0; i < n; ++i)
        {
          left[i] = std::max(left[i] - by[i], by[i]), height[i] = up[i];
          lines[i].add(up[i], to[i], there[i], parts[k]);
        }
      front = to, way = there;
      for (std::size_t i = 0; i + 1 < n; ++i)
        if (dot(front[i + 1] - front[i], way[i] * Complex(0, -1)) <= 0)
          throw std::runtime_error("smoothed normals cross at height " + std::to_string(height[i]) + " above arc length " + std::to_string(nodes[i]) +
                                   ": a longer reach");
    }
  return lines;
}

} // namespace meshgen
