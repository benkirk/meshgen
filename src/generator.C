#include "generator.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace meshgen
{

using libMesh::Real;

AlongWall stations(const std::vector<Real> & places, const std::vector<Real> & values)
{
  if (places.empty() || places.size() != values.size())
    throw std::invalid_argument("stations: a place and a value for each");
  std::vector<Real> logs;
  for (const Real v : values)
    if (v > 0)
      logs.push_back(std::log(v));
    else
      throw std::invalid_argument("a station's value must be above 0");
  if (places.size() == 1)
    return [v = values[0]](Real) { return v; };
  return [c = steady(places, logs, true), a = places.front(), b = places.back()](Real s) { return std::exp(c(std::clamp(s, a, b))); };
}

AlongWall eased(AlongWall quantity, Real reach)
{
  if (!quantity || !(reach > 0) || !std::isfinite(reach))
    throw std::invalid_argument("easing needs a quantity and a reach above 0");
  return [f = std::move(quantity), reach](Real s) {
    const int parts = 32; // to each side
    Real sum = 0, all = 0;
    for (int k = 1 - parts; k < parts; ++k)
      {
        const Real weight = 1 + std::cos(std::acos(Real(-1)) * k / parts);
        sum += weight * std::log(f(s + reach * k / parts)), all += weight;
      }
    return std::exp(sum / all);
  };
}

std::vector<Real> wall_nodes(const Outline & wall, Real largest, Real at_corner, Real growth, unsigned int whole, Real at_tip,
                             const std::vector<WallSize> & wanted)
{
  if (!(largest > 0) || !(at_corner > 0) || !(growth > 1) || whole < 1 || !(at_tip >= 0))
    throw std::invalid_argument("wall nodes: spacings above 0, a growth above 1, one spacing or more between corners");
  const Real all = wall.length();
  for (const auto & w : wanted)
    if (!(w.at >= 0 && w.at <= all))
      throw std::invalid_argument("a spacing is wanted at arc length " + std::to_string(w.at) + ", which is not on the wall");
  std::vector<Real> ends{0};
  for (const auto & c : wall.corners())
    if (c.at > 0 && c.at < all)
      ends.push_back(c.at);
  ends.push_back(all);
  const auto sharp = [&](Real at) {
    return std::any_of(wall.corners().begin(), wall.corners().end(), [&](const auto & c) {
      return c.at == at || (wall.kind() == Outline::Kind::closed && c.at == 0 && at == all);
    });
  };
  std::vector<Real> nodes;
  for (std::size_t k = 0; k + 1 < ends.size(); ++k)
    {
      const Real piece = ends[k + 1] - ends[k];
      Sizes sizes(piece, growth);
      sizes.cap(largest);
      if (k == 0 && at_tip > 0)
        sizes.want(0, at_tip);
      else if (sharp(ends[k]))
        sizes.want(0, at_corner);
      if (sharp(ends[k + 1]))
        sizes.want(piece, at_corner);
      for (const auto & w : wanted) // from beyond a corner too, less and less
        sizes.want(w.at - ends[k], w.size, w.band);
      Real count = sizes.count();
      const unsigned int n = whole * std::max(1, int(std::ceil(count / whole - 1e-9)));
      if (!wanted.empty())
        {
          // A whole number of spacings by a smaller largest one, so that what is wanted stays as it is and both sides of a corner agree
          Real low = piece / n / 2, high = largest;
          for (int turn = 0; turn < 60; ++turn)
            {
              const Real middle = std::sqrt(low * high);
              sizes.cap(middle);
              (sizes.count() > n ? low : high) = middle;
            }
          sizes.cap(high);
          count = sizes.count();
        }
      for (unsigned int c = 0; c < n; ++c)
        nodes.push_back(ends[k] + sizes.place(count * c / n));
    }
  nodes.push_back(all);
  return nodes;
}

std::optional<Real> crossing(const Line & line, Real length, const Outline & curve)
{
  const Complex end = line.at(length), way = [&] {
    const Complex d = end - line.at(length * (1 - 1e-4));
    return d / std::abs(d);
  }();
  // how far outside the curve the point at a distance is
  const auto outside = [&](Real s) {
    const Complex z = s <= length ? line.at(s) : end + way * (s - length);
    const Real n = curve.nearest(z);
    return dot(curve.outward(n), z - curve.at(n));
  };
  const int parts = 200;
  Real a = 0;
  if (outside(0) >= 0)
    return {};
  for (int k = 1; k <= parts; ++k)
    {
      Real b = 4 * length * k / parts;
      if (outside(b) < 0)
        {
          a = b;
          continue;
        }
      for (int turn = 0; turn < 60 && b - a > 1e-14 * b; ++turn)
        {
          const Real c = (a + b) / 2;
          (outside(c) < 0 ? a : b) = c;
        }
      return (a + b) / 2;
    }
  return {};
}

namespace
{

/// Round the layers over the corner whose column is `middle`, between the columns `first` and `last`, which stay. `heights`: of each
/// column's nodes, along it; `split` of them to a layer that was asked for.
void round_layers(const std::vector<Line> & lines, const std::vector<Real> & lengths, std::size_t first, std::size_t middle, std::size_t last,
                  unsigned int split, Real rounding, std::vector<std::vector<Real>> & heights)
{
  const Real reach = 5; // the rounding fades out so many heights from the corner, or sooner: halfway to those two
  const std::size_t n = lines.size(), layers = heights[0].size() - 1;
  const Complex foot = lines[middle].at(0);
  // It is let in from the wall over the nodes' own distance, below which there is nothing to round, and over 20 first cells, so that no
  // few cells take it all up
  const Real start = std::max(std::abs(lines[middle - 1].at(0) - foot), std::abs(lines[middle + 1].at(0) - foot)) + 20 * heights[middle][split];
  std::vector<std::vector<Real>> moved = heights;
  for (std::size_t j = 1; j < layers; ++j)
    {
      // the part of the layer that is rounded, and one node more at each end, which stay
      const Real h = heights[middle][j];
      const auto along = [&](std::size_t from, std::size_t to) {
        Real sum = 0;
        for (std::size_t k = from; k < to; ++k)
          sum += std::abs(lines[k + 1].at(heights[k + 1][j]) - lines[k].at(heights[k][j]));
        return sum;
      };
      const Real far = 1 / std::hypot(1 / (reach * h), 2 / std::min(along(first, middle), along(middle, last)));
      const Real wide = rounding * far / reach * h / (h + start) * (1 - h / lengths[middle]);
      std::size_t low = middle, high = middle;
      std::vector<Complex> before{lines[middle].at(heights[middle][j])}, after = before;
      std::vector<Real> away_before{0}, away_after{0};
      while (low > first && away_before.back() < far)
        --low, before.push_back(lines[low].at(heights[low][j])), away_before.push_back(away_before.back() + std::abs(before.back() - before[before.size() - 2]));
      while (high < last && away_after.back() < far)
        ++high, after.push_back(lines[high].at(heights[high][j])), away_after.push_back(away_after.back() + std::abs(after.back() - after[after.size() - 2]));
      std::vector<Complex> z(before.rbegin(), before.rend());
      std::vector<Real> away(away_before.rbegin(), away_before.rend());
      z.insert(z.end(), after.begin() + 1, after.end()), away.insert(away.end(), away_after.begin() + 1, away_after.end());
      const std::size_t m = z.size();
      if (m < 3)
        continue;
      // (1 - w^2 d^2/ds^2) of the rounded layer is the layer: w falls to 0 at the reach and at the outer boundary
      std::vector<Complex> even = z;
      std::vector<Real> up(m, 0), pivot(m, 1);
      for (std::size_t i = 1; i + 1 < m; ++i)
        {
          const Real a = std::abs(z[i] - z[i - 1]), b = std::abs(z[i + 1] - z[i]), part = std::min(away[i] / far, Real(1)),
                     w = wide * std::pow(1 - part * part, 2), down = 2 * w * w / (a * (a + b));
          up[i] = 2 * w * w / (b * (a + b));
          const Real f = down / pivot[i - 1];
          pivot[i] = 1 + down + up[i] - f * up[i - 1], even[i] += f * even[i - 1];
        }
      for (std::size_t i = m - 1; i-- > 1;)
        even[i] = (even[i] + up[i] * even[i + 1]) / pivot[i];
      // each node goes to where its column meets the rounded layer
      for (std::size_t i = 1; i + 1 < m; ++i)
        {
          const Complex normal = Complex(0, 1) * (even[i + 1] - even[i - 1]);
          moved[low + i][j] += dot(even[i] - z[i], normal) / dot(lines[low + i].way(heights[low + i][j]), normal);
        }
    }
  for (std::size_t k = 0; k < n; ++k)
    if (!std::is_sorted(moved[k].begin(), moved[k].end(), std::less_equal<>()))
      throw std::runtime_error("rounding the layers over the corner turns cells over: less rounding, or fewer layers");
  heights = std::move(moved);
}

} // namespace

namespace
{

Outline closed_body(const Request & r)
{
  if (r.wall.kind() != Outline::Kind::open)
    return r.wall;
  return r.inflow ? mirror_body(r.wall, r.extension) : close_body(r.wall, r.extension);
}

} // namespace

Outline outer_surface(const Request & r)
{
  if (r.outer.curve)
    return *r.outer.curve;
  return offset(closed_body(r), r.outer.distance);
}

Family generate(const libMesh::Parallel::Communicator & comm, const Request & r)
{
  const bool open = r.wall.kind() == Outline::Kind::open, closed = r.wall.kind() == Outline::Kind::closed;
  if (open != (r.extension > 0))
    throw std::invalid_argument(open ? "an open wall needs an extension to close it" : "a closed body takes no extension");
  if (r.inflow && !open)
    throw std::invalid_argument("an inflow plane is for a wall that is open: it is where that starts");
  if (!r.first || r.levels < 1 || r.levels > 16 || r.named >= r.levels || !(r.neighbours > 1))
    throw std::invalid_argument("a mesh needs a first cell's height, from 1 to 16 levels, the spacing named on one of them, and a "
                                "ratio between neighbours above 1");
  if (r.outer.curve.has_value() == (r.outer.distance > 0))
    throw std::invalid_argument("the outer boundary is found by a curve or by a distance");
  if (!(r.outer.level > 0) || !(r.outer.level <= 1))
    throw std::invalid_argument("the outer boundary's level is above 0 and at most 1");
  const Real all = r.wall.length();
  const auto & nodes = r.nodes;
  if (nodes.size() < 3 || nodes.front() != 0 || std::abs(nodes.back() - all) > 1e-12 * all ||
      !std::is_sorted(nodes.begin(), nodes.end(), std::less_equal<>()))
    throw std::invalid_argument("the wall's nodes go up from 0 to the wall's length");
  const unsigned int coarsest = 1u << (r.levels - 1), split = coarsest >> r.named;
  if ((nodes.size() - 1) % coarsest || r.layers % (1u << r.named))
    throw std::invalid_argument("the numbers of spacings along the wall and of layers must halve down to the coarsest level");

  const std::size_t n = nodes.size() - (closed ? 1 : 0);
  const bool given = !r.given.empty();
  if (given && (r.given.size() != n || r.slide.tilt > 0 || r.outer.level != 1))
    throw std::invalid_argument("lines that are given are one for each node, are not slid, and end on the outer surface");

  const Outline around = outer_surface(r);
  // Where the surface around the body has a corner pointing at it, over a compression corner, a field that is 1 there is singular
  // and lines run together. The field is 1 on a rounded surface just beyond, and the lines are cut at the true one.
  const bool pointed = std::any_of(around.joints().begin(), around.joints().end(), [](const auto & j) { return j.turn > 0; });
  std::optional<Shell> shell;
  if (!given)
    {
      const Outline body = closed_body(r);
      shell.emplace(comm, body, pointed ? round_off(around, std::abs(around.at(0) - body.at(0))) : around, r.field);
    }

  // the columns that sliding holds: the ends, and the corners'
  std::vector<std::size_t> held;
  if (!closed)
    held = {0, n - 1};
  for (const auto & c : r.wall.corners())
    {
      std::size_t k = std::min_element(nodes.begin(), nodes.end(),
                                       [&](Real a, Real b) { return std::abs(a - c.at) < std::abs(b - c.at); }) -
                      nodes.begin();
      if (std::abs(nodes[k] - c.at) > 1e-9 * all)
        throw std::invalid_argument("the wall's corner at arc length " + std::to_string(c.at) + " is not a node");
      held.push_back(k);
    }
  std::sort(held.begin(), held.end());
  held.erase(std::unique(held.begin(), held.end()), held.end());

  Family out;
  out.lines = r.given;
  for (std::size_t k = 0; k < n && !given; ++k)
    out.lines.push_back(shell->line(nodes[k], r.tracing));

  if (r.slide.tilt > 0)
    {
      if (held.empty())
        throw std::invalid_argument("sliding needs a column that is held: a corner or an end");
      const auto lines = out.lines;
      const auto side = [&](std::size_t from, std::size_t to) { // `to` may go round
        std::vector<const Line *> l;
        std::vector<Real> psi, share;
        for (std::size_t k = from; k <= to; ++k)
          {
            const Real s = k < n ? nodes[k] : nodes[k - n] + all;
            l.push_back(&lines[k % n]), psi.push_back(shell->conjugate(s));
            if (r.share)
              share.push_back(r.share(nodes[k % n]));
          }
        const auto slid = slide(l, psi, r.outer.level, r.slide, share);
        for (std::size_t k = from + 1; k < to; ++k)
          out.lines[k % n] = slid[k - from];
      };
      for (std::size_t h = 0; h + 1 < held.size(); ++h)
        side(held[h], held[h + 1]);
      if (closed)
        side(held.back(), held.front() + n);
    }

  Spacing spacing;
  spacing.growth = r.growth, spacing.layers = r.layers, spacing.split = split;
  Grid finest;
  finest.across = n, finest.up = r.layers * split + 1, finest.closed = closed;
  finest.points.resize(n * std::size_t(finest.up));
  std::vector<std::vector<Real>> places(n); // of each column's nodes, along it
  Real last_first = 0, first_first = 0;
  unsigned int needed = 0; // the most layers any column needs, once one has too few
  std::size_t neediest = 0;
  const Real most = std::pow(r.neighbours, Real(1) / split) * (1 + 1e-9);
  const auto even = [&](Real a, Real b, std::size_t k) {
    if (std::max(a / b, b / a) > most)
      throw std::invalid_argument("the first cells on either side of arc length " + std::to_string(nodes[k]) + " differ by a factor of " +
                                  std::to_string(std::max(a / b, b / a)) + ": more columns there, or a gentler change, or a larger "
                                  "`neighbours`");
  };
  std::vector<Spacing> asked; // of each column
  const auto inside = [&](const Outline::Corner & c) { return c.angle < std::acos(Real(-1)) && c.at > 0 && c.at < all; }; // a compression corner
  for (std::size_t k = 0; k < n; ++k)
    {
      auto & line = out.lines[k];
      Real length = r.outer.level < 1 ? line.distance(r.outer.level) : line.length();
      if (pointed && r.outer.level == 1)
        if (const Complex end = line.points.back(); std::abs(around.at(around.nearest(end)) - end) > 1e-10 * length)
          {
            length = crossing(line, length, around).value_or(length);
            if (const Real more = length - line.length(); more > 0) // a slid line may end a little short
              line.add(length, end + line.along.back() * more, line.along.back(), line.field.back() * (1 + more / length));
          }
      out.lengths.push_back(length);
      spacing.first = r.first(nodes[k]);
      if (!(spacing.first > 0))
        throw std::invalid_argument("the first cell's height at arc length " + std::to_string(nodes[k]) + " is not above 0");
      if (k > 0)
        even(spacing.first, last_first, k);
      else
        first_first = spacing.first;
      last_first = spacing.first;
      spacing.near.reset();
      if (r.shock)
        if (const auto at = crossing(line, length, r.shock->curve))
          {
            const Real times = r.shock->times ? r.shock->times(nodes[k]) : 1;
            if (!(times > 0))
              throw std::invalid_argument("the cells' size at the shock, at arc length " + std::to_string(nodes[k]) + ", is not above 0");
            spacing.near = Spacing::Near{*at, r.shock->size * times, r.shock->cells};
          }
      if (const unsigned int least = fewest_layers(spacing, length); least > std::max(needed, r.layers))
        needed = least, neediest = k;
      if (needed > 0)
        continue; // no mesh; how many layers would do for all the columns is still to be told
      asked.push_back(spacing);
    }
  if (needed > 0)
    throw std::invalid_argument("the columns need up to " + std::to_string(needed) + " layers, the most at arc length " +
                                std::to_string(nodes[neediest]) + " of the wall, and have " + std::to_string(r.layers));
  if (closed)
    even(first_first, last_first, 0);
  const bool rounded = r.rounding > 0 && std::any_of(r.wall.corners().begin(), r.wall.corners().end(), [&](const auto & c) { return inside(c); });
  for (int turn = 0;; ++turn)
    {
      for (std::size_t k = 0; k < n; ++k)
        try
          {
            places[k] = heights(asked[k], out.lengths[k]);
          }
        catch (const std::invalid_argument & e)
          {
            throw std::invalid_argument("at arc length " + std::to_string(nodes[k]) + " of the wall, " + e.what() +
                                        (turn > 0 ? ", with cells that grow more slowly to make room for the rounding over a corner" : ""));
          }
      if (!rounded)
        break;
      for (const auto & c : r.wall.corners())
        if (inside(c))
          {
            const auto column = [&](Real at) {
              return std::size_t(std::min_element(nodes.begin(), nodes.end(), [&](Real a, Real b) { return std::abs(a - at) < std::abs(b - at); }) -
                                 nodes.begin());
            };
            Real before = 0, after = all; // the corners, or the wall's ends, on either side
            for (const auto & other : r.wall.corners())
              if (other.at < c.at)
                before = std::max(before, other.at);
              else if (other.at > c.at)
                after = std::min(after, other.at);
            round_layers(out.lines, out.lengths, column(before), column(c.at), std::min(column(after), n - 1), split, r.rounding, places);
          }
      // rounding draws some cells out: lay the layers again, growing more slowly, until none grows faster than was asked
      Real worst = 1;
      for (const auto & s : places)
        for (std::size_t j = 2 * split; j < s.size(); j += split)
          {
            const Real a = s[j] - s[j - split], b = s[j - split] - s[j - 2 * split];
            worst = std::max(worst, std::max(a / b, b / a));
          }
      if (worst <= r.growth * (1 + 1e-6))
        break;
      if (turn == 8)
        throw std::runtime_error("the layers rounded over a corner grow by " + std::to_string(worst) + " a cell: less rounding, or a larger growth");
      for (auto & a : asked)
        a.growth = 1 + (a.growth - 1) * std::pow((r.growth - 1) / (worst - 1), Real(1.3));
    }
  for (std::size_t k = 0; k < n; ++k)
    {
      const auto & s = places[k];
      for (std::size_t j = 0; j < s.size(); ++j)
        finest.points[k + n * j] = out.lines[k].at(s[j]);
      // the ends of the column to the last digit: on the wall and, where the mesh ends there, on the surface around it
      finest.points[k] = r.wall.at(nodes[k]);
      if (r.outer.level == 1)
        finest.points[k + n * (s.size() - 1)] = around.at(around.nearest(finest.points[k + n * (s.size() - 1)]));
    }
  // the columns on the line of symmetry lie on it, and an inflow plane is one
  if (r.inflow)
    for (std::size_t j = 0; j < finest.up; ++j)
      finest.points[n * j].real(r.wall.at(0).real());
  else if (r.wall.kind() == Outline::Kind::half || (open && std::abs(r.wall.at(0).imag()) < 1e-9 * all))
    for (std::size_t j = 0; j < finest.up; ++j)
      {
        finest.points[n * j].imag(0);
        if (!open)
          finest.points[n * j + n - 1].imag(0);
      }

  for (unsigned int by = coarsest; by >= 1; by /= 2)
    out.levels.push_back(finest.every(by));
  return out;
}

} // namespace meshgen
