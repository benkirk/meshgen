#include "slide.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace meshgen
{

using libMesh::Real;

namespace
{

constexpr Real pi = 3.14159265358979323846;

/// One level of the field, known where the lines cross it. Between them everything is a spline in the level's own arc length: a
/// level above the wall is a smooth curve, the field along it too, whatever the columns' spacing does or the wall below. (In the
/// columns' number, or in psi, one of the two is not smooth beside a corner.)
class Level
{
public:
  Level(const std::vector<const Line *> & lines, const std::vector<Real> & p, Real phi) : psi(p)
  {
    std::vector<Real> distance;
    std::vector<Complex> at, up;
    side.push_back(0);
    for (const auto * line : lines)
      {
        distance.push_back(line->distance(phi));
        at.push_back(phi == 0 ? line->points.front() : line->at(distance.back()));
        up.push_back(phi == 0 ? line->along.front() : line->way(distance.back()));
        if (at.size() > 1)
          side.push_back(side.back() + std::abs(at.back() - at[at.size() - 2]));
      }
    // first by chords, then twice by the length of the curve that the last ones give
    for (int turn = 0; turn < 2; ++turn)
      {
        point = spline(side, at);
        std::vector<Real> length{0};
        for (std::size_t k = 1; k < side.size(); ++k)
          {
            const Real middle = (side[k - 1] + side[k]) / 2, half = (side[k] - side[k - 1]) / 2, g = half * std::sqrt(Real(0.6));
            length.push_back(length.back() + half / 9 *
                                                 (5 * std::abs(point.slope(middle - g)) + 8 * std::abs(point.slope(middle)) +
                                                  5 * std::abs(point.slope(middle + g))));
          }
        side = length;
      }
    point = spline(side, at), way = spline(side, up), height = spline(side, distance), across = spline(side, psi);
  }

  /// Where along the level psi has a value
  Real where(Real value) const
  {
    const std::size_t k = std::clamp<std::size_t>(std::upper_bound(psi.begin(), psi.end(), value) - psi.begin(), 1, psi.size() - 1);
    Real a = side[k - 1], b = side[k], fa = psi[k - 1] - value, fb = psi[k] - value;
    if (fa >= 0 || fb <= 0)
      return fa >= 0 ? a : b;
    for (int turn = 0; turn < 100 && b - a > 1e-15 * side.back(); ++turn)
      {
        const Real c = turn % 3 == 2 ? (a + b) / 2 : a + (b - a) * (fa / (fa - fb)), fc = across(c) - value;
        if (fc == 0 || c <= a || c >= b)
          return c;
        (fc < 0 ? a : b) = c, (fc < 0 ? fa : fb) = fc;
      }
    return (a + b) / 2;
  }

  std::vector<Real> psi, side; ///< at the lines: psi, and arc length along the level
  Cubic<Real> height, across;
  Cubic<Complex> point, way;
};

class Rule
{
public:
  Rule(const std::vector<const Line *> & l, const std::vector<Real> & psi, const Slide & h, const std::vector<Real> & s)
    : lines(l), own(psi), how(h), share(s), first(0), last(psi.size() - 1)
  {
    if (share.empty())
      share.assign(psi.size(), 1);
    if (share.size() != psi.size())
      throw std::invalid_argument("each column has its share of the sliding");
    while (first + 1 < last && share[first + 1] <= 0)
      ++first;
    while (last > first + 1 && share[last - 1] <= 0)
      --last;
  }
  bool idle() const { return last < first + 2 || !(how.tilt > 0); }

  struct Motion
  {
    std::vector<Real> speed, left; ///< d psi / d phi, and how far each column still is from even spacing
  };

  /// Even spacing, and the gaps, are taken over the columns from the last one held at each end.
  Motion operator()(const std::vector<Real> & psi, Real phi) const
  {
    const Level level(lines, own, phi);
    const std::size_t n = psi.size();
    std::vector<Real> side;
    for (const Real p : psi)
      side.push_back(level.where(p));
    Motion m{std::vector<Real>(n, 0), std::vector<Real>(n, 0)};
    const Real low = side[first], high = side[last];
    Real wide = 0, narrow = std::numeric_limits<Real>::infinity();
    for (std::size_t k = first; k < last; ++k)
      {
        const Real gap = side[k + 1] - side[k];
        wide = std::max(wide, gap), narrow = std::min(narrow, gap);
      }
    if (!(narrow > 0))
      throw std::runtime_error("sliding brought two columns together");
    const Real soft = ramp(std::log(wide / narrow / how.ratio) / std::log(how.band)), slope = std::tan(how.tilt * pi / 180);
    Real rate = std::numeric_limits<Real>::infinity();
    for (std::size_t k = first + 1; k < last; ++k)
      {
        const Real want = low + (high - low) * Real(k - first) / Real(last - first);
        m.left[k] = level.across(want) - psi[k];
        m.speed[k] = share[k] * m.left[k];
        const Real room = slope * ramp(level.height(side[k]) / how.start);
        rate = std::min(rate, room / std::max(std::abs(m.speed[k]), 1e-12 * (psi[n - 1] - psi[0])));
      }
    for (auto & v : m.speed)
      v *= rate * soft;
    return m;
  }

private:
  const std::vector<const Line *> & lines;
  std::vector<Real> own; ///< the lines' psi
  Slide how;
  std::vector<Real> share;
  std::size_t first, last;
};

} // namespace

std::vector<Line> slide(const std::vector<const Line *> & lines, const std::vector<Real> & start, Real top, const Slide & how,
                        const std::vector<Real> & share)
{
  const std::size_t n = lines.size();
  if (n != start.size() || !(how.tilt >= 0 && how.tilt < 80) || !(how.start > 0) || !(how.ratio >= 1) || !(how.band > 1))
    throw std::invalid_argument("sliding: a tilt from 0 to 80 degrees, a start above 0, a ratio of 1 or more, a band above 1");
  std::vector<Line> out;
  if (n >= 4)
    if (const Rule rule(lines, start, how, share); !rule.idle())
      {
        // levels at heights that grow evenly in their logarithm, on the line in the middle
        const Line & middle = *lines[n / 2];
        const Real length = middle.distance(top), low = std::min(how.start, length) / 100;
        std::vector<Real> levels{0};
        const int steps = 240;
        for (int k = 0; k < steps; ++k)
          levels.push_back(middle.phi(low * std::pow(length / low, Real(k) / steps)));
        levels.push_back(top);

        // up to the first level, a hundredth of `start`, the columns keep to their lines
        std::vector<std::vector<Real>> psi{start, start}, speed{std::vector<Real>(n, 0), rule(start, levels[1]).speed};
        constexpr int parts = 2;
        for (std::size_t j = 1; j + 1 < levels.size(); ++j)
          {
            auto p = psi.back();
            const Real h = (levels[j + 1] - levels[j]) / parts;
            std::vector<Real> v(n, 0);
            for (int m = 0; m < parts; ++m)
              {
                const Real phi = levels[j] + m * h;
                auto half = p;
                const auto a = rule(p, phi);
                for (std::size_t k = 0; k < n; ++k)
                  half[k] += h / 2 * a.speed[k];
                const auto b = rule(half, phi + h / 2);
                Real over = 1; // never past the even spacing
                for (std::size_t k = 1; k + 1 < n; ++k)
                  over = std::max(over, h * std::abs(b.speed[k]) / std::max(std::abs(b.left[k]), 1e-300));
                for (std::size_t k = 0; k < n; ++k)
                  p[k] += h * b.speed[k] / over;
              }
            v = rule(p, levels[j + 1]).speed;
            psi.push_back(p), speed.push_back(v);
          }

        std::vector<std::vector<Complex>> at(n), along(n);
        for (std::size_t j = 0; j < levels.size(); ++j)
          {
            const Level level(lines, start, levels[j]);
            for (std::size_t k = 0; k < n; ++k)
              {
                const Real side = level.where(psi[j][k]);
                at[k].push_back(level.point(side));
                // the line's own direction there, tilted toward the wall's
                const Complex way = level.way(side);
                along[k].push_back(way / std::abs(way) * std::polar(Real(1), -std::atan(speed[j][k])));
              }
          }
        for (std::size_t k = 0; k < n; ++k)
          {
            if (k == 0 || k + 1 == n)
              {
                out.push_back(*lines[k]);
                continue;
              }
            Line line;
            const auto & own = *lines[k];
            Real s = own.distance(levels[1]);
            for (std::size_t m = 0; own.s[m] < s * (1 - 1e-9); ++m)
              line.add(own.s[m], own.points[m], own.along[m], own.field[m]);
            line.add(s, at[k][1], along[k][1], levels[1]);
            for (std::size_t j = 2; j < levels.size(); ++j)
              {
                // each piece as the arc of a circle that its two directions make
                const Real turn = std::arg(along[k][j] / along[k][j - 1]) / 2;
                s += std::abs(at[k][j] - at[k][j - 1]) * (std::abs(turn) < 1e-6 ? 1 : turn / std::sin(turn));
                line.add(s, at[k][j], along[k][j], levels[j]);
              }
            out.push_back(line);
          }
        return out;
      }
  for (const auto * l : lines)
    out.push_back(*l);
  return out;
}

} // namespace meshgen
