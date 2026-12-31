#include "grow.h"

#include "spacing.h"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>
#include <string>

namespace meshgen
{

using libMesh::Point;
using libMesh::Real;

namespace
{

/// The levels' split of one layer that is named, on the finest one. Throws for a request that makes no family.
unsigned int split_of(const GrowRequest & r)
{
  const std::size_t levels = r.walls.size();
  if (levels < 1 || levels > 16 || r.named >= levels || !r.first || r.layers < 1 || !(r.neighbours > 1))
    throw std::invalid_argument("a volume needs a wall for each of 1 to 16 levels, a first cell's height, layers, the spacing named on one of the levels, and a ratio between neighbours above 1");
  if (r.layers % (1u << r.named))
    throw std::invalid_argument("the number of layers must halve down to the coarsest level");
  return (1u << (levels - 1)) >> r.named;
}

void look_at_walls(const GrowRequest & r)
{
  for (std::size_t l = 0; l < r.walls.size(); ++l)
    {
      const auto & wall = r.walls[l];
      const std::string which = "the wall of level " + std::to_string(l);
      if (const auto found = look_over(wall); !found.faults.empty())
        throw std::invalid_argument(which + " has " + std::to_string(found.faults.size()) + " faults, the first: " + words(found.faults[0].kind));
      if (const Real off = off_shape(wall, r.body); !(off <= 1e-12 * r.body.size()))
        throw std::invalid_argument(which + " is off its body by up to " + std::to_string(off / r.body.size()) + " of the body's size");
      if (l > 0)
        if (const auto & coarse = r.walls[l - 1].points; coarse.size() >= wall.points.size() || !std::equal(coarse.begin(), coarse.end(), wall.points.begin()))
          throw std::invalid_argument(which + " does not begin with the nodes of the coarser one");
    }
}

} // namespace

std::vector<Column> straight(const GrowRequest & r)
{
  const auto shell = straight_columns(r.walls.back(), r.body, r.outer, {0, 1});
  std::vector<Column> columns(shell.columns);
  for (std::size_t i = 0; i < shell.columns; ++i)
    {
      const Point way = shell.at(i, 1) - shell.at(i, 0);
      columns[i].add(0, shell.at(i, 0), way.unit(), 0), columns[i].add(way.norm(), shell.at(i, 1), way.unit(), 1);
    }
  return columns;
}

Grown grow(const libMesh::Parallel::Communicator & comm, const GrowRequest & r)
{
  const unsigned int split = split_of(r);
  look_at_walls(r);
  ShellLayers layers = r.shell;
  if (layers.number == 0)
    layers.number = r.layers * split;
  auto marched = march(ShellField(comm, r.walls.back(), r.body, r.outer, layers), r.marching);
  auto out = lay(r, std::move(marched.columns));
  out.crossings = marched.crossings;
  return out;
}

Grown lay(const GrowRequest & r, std::vector<Column> columns)
{
  const unsigned int split = split_of(r), finest = r.layers * split;
  look_at_walls(r);
  const auto & wall = r.walls.back();
  const std::size_t n = wall.points.size();
  if (columns.size() != n)
    throw std::invalid_argument("there is one column for each node of the finest wall");

  // Between its nodes the shell's outer side is flat, and a line that ends there ends a little inside the true surface: on to that
  for (auto & c : columns)
    {
      if (c.points.size() < 2)
        throw std::invalid_argument("a column has two points or more");
      const Point end = r.outer.onto(c.points.back());
      c.s.back() += (end - c.points.back()) * c.along.back();
      c.points.back() = end;
      if (!(c.s.back() > c.s[c.s.size() - 2]))
        throw std::runtime_error("a column's last step is shorter than what it ends off the outer surface: fewer steps, or a finer shell");
    }

  std::vector<Real> first(n);
  for (std::size_t i = 0; i < n; ++i)
    if (first[i] = r.first(wall.points[i]); !(first[i] > 0))
      throw std::invalid_argument("the first cell's height at the wall's node " + std::to_string(i) + " is not above 0");
  const Real most = std::pow(r.neighbours, Real(1) / split) * (1 + 1e-9);
  for (const auto & q : wall.quads)
    for (unsigned int e = 0; e < 4; ++e)
      if (const Real by = first[q[e]] / first[q[(e + 1) % 4]]; by > most)
        throw std::invalid_argument("the first cells at the wall's nodes " + std::to_string(q[e]) + " and " + std::to_string(q[(e + 1) % 4]) + " differ by a factor of " + std::to_string(by) +
                                    ": a finer wall there, or a gentler change, or a larger `neighbours`");

  Volume whole;
  whole.quads = wall.quads, whole.columns = n, whole.up = finest + 1;
  whole.points.resize(n * whole.up);
  Spacing spacing;
  spacing.growth = r.growth, spacing.layers = r.layers, spacing.split = split;
  unsigned int needed = 0; // the most layers any column needs, once one has too few
  std::size_t neediest = 0;
  for (std::size_t i = 0; i < n; ++i)
    {
      spacing.first = first[i];
      if (const unsigned int least = fewest_layers(spacing, columns[i].length()); least > std::max(needed, r.layers))
        needed = least, neediest = i;
      if (needed > 0)
        continue; // no volume; how many layers would do for all the columns is still to be told
      const auto places = heights(spacing, columns[i].length());
      for (unsigned int j = 0; j < whole.up; ++j)
        whole.points[whole.node(i, j)] = j == 0 ? wall.points[i] : j == finest ? columns[i].points.back() : columns[i].at(places[j]);
    }
  if (needed > 0)
    throw std::invalid_argument("the columns need up to " + std::to_string(needed) + " layers, the most at the wall's node " + std::to_string(neediest) + ", and have " + std::to_string(r.layers));

  Grown out;
  for (std::size_t l = 0; l < r.walls.size(); ++l)
    {
      const unsigned int every = 1u << (r.walls.size() - 1 - l);
      Volume v;
      v.quads = r.walls[l].quads, v.columns = r.walls[l].points.size(), v.up = finest / every + 1;
      for (unsigned int j = 0; j < v.up; ++j)
        v.points.insert(v.points.end(), whole.points.begin() + whole.node(0, j * every), whole.points.begin() + whole.node(0, j * every) + v.columns);
      out.levels.push_back(std::move(v));
    }
  out.columns = std::move(columns);
  return out;
}

Evenness evenness(const Surface & surface)
{
  const auto a = areas(surface);
  const Real mean = std::accumulate(a.begin(), a.end(), Real(0)) / a.size();
  Evenness e;
  for (const Real x : a)
    e.variation += (x - mean) * (x - mean);
  e.variation = std::sqrt(e.variation / a.size()) / mean;
  e.extremes = *std::max_element(a.begin(), a.end()) / *std::min_element(a.begin(), a.end());
  const auto across = neighbours(surface);
  for (std::size_t q = 0; q < a.size(); ++q)
    for (const auto & other : across[q])
      e.neighbours = std::max(e.neighbours, a[q] / a[other.quad]);
  return e;
}

VolumeMeasures measure(const Volume & v)
{
  VolumeMeasures m;
  std::size_t corners = 0, outer = 0;
  for (unsigned int j = 1; j < v.up; ++j)
    for (const auto & q : v.quads)
      for (unsigned int k = 0; k < 4; ++k)
        {
          const Point & x = v.at(q[k], j);
          const Real skew = degrees_between((v.at(q[(k + 1) % 4], j) - x).cross(v.at(q[(k + 3) % 4], j) - x), x - v.at(q[k], j - 1));
          m.skew = std::max(m.skew, skew), m.skew_rms += skew * skew, ++corners;
          if (j + 1 == v.up)
            m.outer_skew = std::max(m.outer_skew, skew), m.outer_skew_rms += skew * skew, ++outer;
        }
  m.skew_rms = std::sqrt(m.skew_rms / corners), m.outer_skew_rms = std::sqrt(m.outer_skew_rms / outer);
  for (std::size_t i = 0; i < v.columns; ++i)
    for (unsigned int j = 2; j < v.up; ++j)
      {
        const Real a = (v.at(i, j) - v.at(i, j - 1)).norm(), b = (v.at(i, j - 1) - v.at(i, j - 2)).norm();
        m.growth = std::max({m.growth, a / b, b / a});
      }
  return m;
}

} // namespace meshgen
