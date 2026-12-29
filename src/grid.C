#include "grid.h"

#include "columns.h"

#include "libmesh/mesh_base.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace meshgen
{

using libMesh::Real;

namespace
{

constexpr Real degrees = 180 / 3.14159265358979323846;

Real ratio(Real a, Real b) { return std::max(a / b, b / a); }

} // namespace

Grid Grid::every(unsigned int n) const
{
  const unsigned int steps = closed ? across : across - 1;
  if (n < 1 || steps % n || (up - 1) % n)
    throw std::invalid_argument("the mesh has no coarser one of every so many columns and layers");
  Grid g;
  g.across = steps / n + (closed ? 0 : 1), g.up = (up - 1) / n + 1, g.closed = closed;
  for (unsigned int j = 0; j < g.up; ++j)
    for (unsigned int i = 0; i < g.across; ++i)
      g.points.push_back(at(n * i, n * j));
  return g;
}

Grid Grid::scaled(Real by) const
{
  Grid g = *this;
  for (auto & p : g.points)
    p *= by;
  return g;
}

void Grid::fill(libMesh::MeshBase & mesh, libMesh::ElemType type, const SideNumbers & numbers) const
{
  if (mesh.n_nodes() != 0)
    throw std::invalid_argument("the mesh to build into is not empty");
  mesh.allow_renumbering(false);
  mesh.set_mesh_dimension(2);
  mesh.set_spatial_dimension(2);
  for (std::size_t n = 0; n < points.size(); ++n)
    mesh.add_point(libMesh::Point(points[n].real(), points[n].imag()), n);
  connect(mesh, Columns{across, up, closed}, type, numbers);
}

GridMeasures measure(const Grid & g)
{
  GridMeasures m;
  const int n = g.across, nj = g.up;
  const auto p = [&](int i, int j) { return g.at(g.closed ? (i + n) % n : i, j); };
  const int cells = g.closed ? n : n - 1;
  for (int i = 0; i < cells; ++i)
    for (int j = 0; j + 1 < nj; ++j)
      {
        const Complex q[4] = {p(i, j), p(i + 1, j), p(i + 1, j + 1), p(i, j + 1)};
        for (int k = 0; k < 4; ++k)
          {
            const Complex a = q[(k + 1) % 4] - q[k], b = q[(k + 3) % 4] - q[k];
            m.scaled_jacobian = std::min(m.scaled_jacobian, cross(a, b) / std::abs(a) / std::abs(b));
          }
      }
  for (int i = 0; i < n; ++i)
    for (int j = 1; j + 1 < nj; ++j)
      m.growth = std::max(m.growth, ratio(std::abs(p(i, j + 1) - p(i, j)), std::abs(p(i, j) - p(i, j - 1))));
  for (int i = 0; i < cells; ++i)
    m.first_cells = std::max(m.first_cells, ratio(std::abs(p(i, 1) - p(i, 0)), std::abs(p(i + 1, 1) - p(i + 1, 0))));
  const int low = g.closed ? 0 : 1, high = g.closed ? n : n - 1; // columns with a neighbour on both sides
  const auto turn = [&](int i, int j) { return std::arg((p(i + 1, j) - p(i, j)) / (p(i, j) - p(i - 1, j))) * degrees; };
  for (int j = 0; j < nj; ++j)
    for (int i = low; i < high; ++i)
      {
        const Complex along = p(i + 1, j) - p(i - 1, j), rise = p(i, std::min(j + 1, nj - 1)) - p(i, std::max(j - 1, 0));
        m.skew = std::max(m.skew, std::abs(std::atan2(dot(along, rise), cross(along, rise))) * degrees);
        if (i + 1 < high || g.closed)
          if (const Real jump = std::abs(turn(i + 1, j) - turn(i, j)); jump > m.turn_jump)
            m.turn_jump = jump, m.turn_column = i, m.turn_layer = j;
      }
  return m;
}

Real neighbours(const std::vector<Real> & places, unsigned int every)
{
  if (every < 1 || places.size() < 2 || (places.size() - 1) % every)
    throw std::invalid_argument("the nodes have no coarser ones of every so many");
  Real most = 1;
  for (std::size_t i = every; i + every < places.size(); i += every)
    most = std::max(most, ratio(places[i] - places[i - every], places[i + every] - places[i]));
  return most;
}

Real kink(const Grid & g, const OverCorner & where)
{
  Real most = 0;
  for (unsigned int i = 1; i + 1 < g.across; ++i)
    if (std::abs(g.at(i, 0) - where.corner) < where.reach)
      for (unsigned int j = 1; j + 1 < g.up; ++j)
        if (const Real up = std::abs(g.at(i, j) - g.at(i, 0)); up > where.above && up < where.below)
          most = std::max(most, std::abs(std::arg((g.at(i + 1, j) - g.at(i, j)) / (g.at(i, j) - g.at(i - 1, j)))) * degrees);
  return most;
}

Facing facing(const Grid & grid, Complex stream)
{
  if (grid.across < 2 || grid.up < 1 || !(std::abs(stream) > 0))
    throw std::invalid_argument("facing a stream takes a mesh with an outer boundary, and a stream");
  Facing found{90, 0};
  for (unsigned int i = 0; i + (grid.closed ? 0 : 1) < grid.across; ++i)
    {
      const Complex side = grid.at((i + 1) % grid.across, grid.up - 1) - grid.at(i, grid.up - 1), outward = side * Complex(0, 1);
      const Real tilt = std::asin(std::clamp(-dot(outward, stream) / (std::abs(outward) * std::abs(stream)), Real(-1), Real(1))) * 180 / std::acos(Real(-1));
      if (tilt < found.least)
        found = {tilt, i};
    }
  return found;
}

void require_facing(const Facing & found, Real least)
{
  if (!(found.least >= least))
    throw std::runtime_error("the outer boundary faces the stream by " + std::to_string(found.least) + " degrees at its side " +
                             std::to_string(found.column) + ", and " + std::to_string(least) + " are asked for");
}

Real axis_angle(const Grid & g, bool last)
{
  if (g.closed || g.across < 3)
    throw std::invalid_argument("the axis rule is for a mesh whose first or last column is on y = 0");
  Real worst = 0;
  for (unsigned int j = 0; j < g.up; ++j)
    {
      const auto p = [&](unsigned int k) { return g.at(last ? g.across - 1 - k : k, j); };
      if (std::abs(p(0).imag()) > 1e-9 * std::abs(p(2) - p(0)))
        throw std::invalid_argument("the axis rule is for a mesh whose first or last column is on y = 0");
      const Real y1 = p(1).imag(), y2 = p(2).imag(), s1 = (p(1) - p(0)).real() / y1, s2 = (p(2) - p(0)).real() / y2;
      worst = std::max(worst, std::abs(std::atan((s1 * y2 - s2 * y1) / (y2 - y1))) * degrees);
    }
  return worst;
}

} // namespace meshgen
