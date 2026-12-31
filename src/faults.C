#include "faults.h"

#include "mesh_file.h"

#include "libmesh/boundary_info.h"
#include "libmesh/elem.h"
#include "libmesh/enum_elem_type.h"
#include "libmesh/mesh_base.h"
#include "libmesh/node.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <unordered_map>

namespace meshgen
{

using libMesh::dof_id_type;
using libMesh::Elem;
using libMesh::Point;
using libMesh::Real;

namespace
{

// A corner whose scaled Jacobian is within this of zero is flat. Round-off in a corner is about 1e-16 over the cell's
// height in units of its distance from the origin, so a first cell of 1e-6 is still told from a flat one.
constexpr Real flat = 1e-10;

// Tangents t[direction][point] of the cell's map, each to a positive factor
struct Tangents
{
  std::vector<std::vector<Point>> t;
};

Tangents tangents(const Elem & e)
{
  const auto x = [&](unsigned int n) -> const Point & { return e.point(n); };
  if (e.type() == libMesh::QUAD4)
    return {{{x(1) - x(0), x(1) - x(0), x(2) - x(3), x(2) - x(3)}, {x(3) - x(0), x(2) - x(1), x(2) - x(1), x(3) - x(0)}}};
  if (e.type() == libMesh::HEX8)
    return {{{x(1) - x(0), x(1) - x(0), x(2) - x(3), x(2) - x(3), x(5) - x(4), x(5) - x(4), x(6) - x(7), x(6) - x(7)},
             {x(3) - x(0), x(2) - x(1), x(2) - x(1), x(3) - x(0), x(7) - x(4), x(6) - x(5), x(6) - x(5), x(7) - x(4)},
             {x(4) - x(0), x(5) - x(1), x(6) - x(2), x(7) - x(3), x(4) - x(0), x(5) - x(1), x(6) - x(2), x(7) - x(3)}}};
  // QUAD9: at[j][i] is the node at xi = i - 1, eta = j - 1; d is the derivative at a node of the parabola through three
  static constexpr unsigned int at[3][3] = {{0, 4, 1}, {7, 8, 5}, {3, 6, 2}};
  static constexpr Real d[3][3] = {{-1.5, 2, -0.5}, {-0.5, 0, 0.5}, {0.5, -2, 1.5}};
  Tangents out{{std::vector<Point>(9), std::vector<Point>(9)}};
  for (int j = 0; j < 3; ++j)
    for (int i = 0; i < 3; ++i)
      for (int k = 0; k < 3; ++k)
        {
          out.t[0][at[j][i]] += d[i][k] * x(at[j][k]);
          out.t[1][at[j][i]] += d[j][k] * x(at[k][i]);
        }
  return out;
}

// The sides of the mesh, each known by its nodes in order of their numbers
struct Side
{
  std::vector<dof_id_type> cells;
  unsigned int side = 0; // on cells[0]
  std::set<libMesh::boundary_id_type> sets;
};
using Sides = std::map<std::vector<dof_id_type>, Side>;

Sides sides_of(const libMesh::MeshBase & mesh)
{
  Sides sides;
  std::vector<libMesh::boundary_id_type> ids;
  for (const auto * e : mesh.element_ptr_range())
    for (unsigned int s = 0; s < e->n_sides(); ++s)
      {
        std::vector<dof_id_type> key;
        for (const auto n : e->nodes_on_side(s))
          key.push_back(e->node_id(n));
        std::sort(key.begin(), key.end());
        auto & side = sides[key];
        if (side.cells.empty())
          side.side = s;
        side.cells.push_back(e->id());
        mesh.get_boundary_info().boundary_ids(e, s, ids);
        side.sets.insert(ids.begin(), ids.end());
      }
  return sides;
}

// The shortest edge at each node, leaving out edges of no length: what "at one place" is measured against
std::unordered_map<dof_id_type, Real> shortest_edges(const libMesh::MeshBase & mesh, Real no_length)
{
  std::unordered_map<dof_id_type, Real> h;
  for (const auto * e : mesh.element_ptr_range())
    for (unsigned int k = 0; k < e->n_edges(); ++k)
      {
        const auto on = e->nodes_on_edge(k); // the two ends first, then a QUAD9's middle node
        const Real length = (e->point(on[0]) - e->point(on[1])).norm();
        if (length > no_length)
          for (const auto n : on)
            {
              auto & least = h.try_emplace(e->node_id(n), length).first->second;
              least = std::min(least, length);
            }
      }
  return h;
}

// Pairs of nodes at one place: closer than a millionth of the shortest edge at either, or than round-off
std::vector<std::pair<dof_id_type, dof_id_type>> coincident(const libMesh::MeshBase & mesh)
{
  Real far = 0;
  for (const auto * n : mesh.node_ptr_range())
    for (unsigned int k = 0; k < 3; ++k)
      far = std::max(far, std::abs((*n)(k)));
  const Real roundoff = 1e-14 * far;
  const auto edges = shortest_edges(mesh, roundoff);
  std::vector<dof_id_type> ids;
  std::vector<Point> points;
  std::vector<Real> reach;
  for (const auto * n : mesh.node_ptr_range())
    {
      const auto h = edges.find(n->id());
      ids.push_back(n->id()), points.push_back(*n);
      reach.push_back(std::max(roundoff, h == edges.end() ? 0 : 1e-6 * h->second));
    }
  std::vector<std::pair<dof_id_type, dof_id_type>> pairs;
  for (const auto & [a, b] : close_pairs(points, reach))
    pairs.emplace_back(ids[a], ids[b]);
  return pairs;
}

} // namespace

std::vector<std::pair<std::size_t, std::size_t>> close_pairs(const std::vector<Point> & points, const std::vector<Real> & reach)
{
  if (points.size() != reach.size())
    throw std::invalid_argument("each point has a reach");
  Point low(1e300, 1e300, 1e300);
  Real most = 0;
  for (std::size_t n = 0; n < points.size(); ++n)
    {
      for (unsigned int k = 0; k < 3; ++k)
        low(k) = std::min(low(k), points[n](k));
      most = std::max(most, reach[n]);
    }
  if (most == 0)
    most = std::numeric_limits<Real>::min(); // every point at the origin

  // A box of the size of a few reaches holds the points in it; a point looks in the boxes its reach touches.
  const Real box = 4 * most;
  using Key = std::array<long long, 3>;
  struct Hash
  {
    std::size_t operator()(const Key & k) const
    {
      std::size_t h = 0;
      for (const auto i : k)
        h = (h ^ static_cast<std::size_t>(i)) * 0x9E3779B97F4A7C15ull, h ^= h >> 29;
      return h;
    }
  };
  std::unordered_map<Key, std::vector<std::size_t>, Hash> boxes;
  const auto index = [&](Real x, unsigned int k) { return static_cast<long long>(std::floor((x - low(k)) / box)); };
  std::vector<std::pair<std::size_t, std::size_t>> pairs;
  for (std::size_t n = 0; n < points.size(); ++n)
    {
      const auto & x = points[n];
      for (auto i = index(x(0) - most, 0); i <= index(x(0) + most, 0); ++i)
        for (auto j = index(x(1) - most, 1); j <= index(x(1) + most, 1); ++j)
          for (auto k = index(x(2) - most, 2); k <= index(x(2) + most, 2); ++k)
            if (const auto found = boxes.find({i, j, k}); found != boxes.end())
              for (const auto m : found->second)
                if ((x - points[m]).norm() <= std::max(reach[n], reach[m]))
                  pairs.emplace_back(m, n);
      boxes[{index(x(0), 0), index(x(1), 1), index(x(2), 2)}].push_back(n);
    }
  return pairs;
}

const char * words(FaultKind kind)
{
  switch (kind)
    {
    case FaultKind::inverted_cell:
      return "cell turned over";
    case FaultKind::flat_cell:
      return "flat cell";
    case FaultKind::boundary_side_no_set:
      return "boundary side in no side set";
    case FaultKind::boundary_side_many_sets:
      return "boundary side in more than one side set";
    case FaultKind::interior_side_in_set:
      return "interior side in a side set";
    case FaultKind::crowded_side:
      return "side of more than two cells";
    case FaultKind::coincident_nodes:
      return "two nodes at one place";
    case FaultKind::unused_node:
      return "node of no cell";
    }
  return "";
}

std::size_t MeshReport::count(FaultKind kind) const
{
  return std::count_if(faults.begin(), faults.end(), [&](const Fault & f) { return f.kind == kind; });
}

Real scaled_jacobian(const Elem & cell)
{
  require_supported(cell);
  const auto t = tangents(cell).t;
  std::vector<Real> longest(t.size(), 0);
  for (std::size_t d = 0; d < t.size(); ++d)
    for (const auto & v : t[d])
      longest[d] = std::max(longest[d], v.norm());
  Real least = std::numeric_limits<Real>::infinity();
  for (std::size_t p = 0; p < t[0].size(); ++p)
    {
      Real lengths = 1;
      bool gone = false; // a tangent of no length has no direction: what is left of it is round-off
      for (std::size_t d = 0; d < t.size(); ++d)
        {
          const Real length = t[d][p].norm();
          gone = gone || length <= flat * longest[d];
          lengths *= length;
        }
      const Real j = t.size() == 2 ? t[0][p](0) * t[1][p](1) - t[0][p](1) * t[1][p](0) : t[0][p].cross(t[1][p]) * t[2][p];
      least = std::min(least, gone ? 0 : j / lengths);
    }
  return least;
}

MeshReport look_over(const libMesh::MeshBase & mesh)
{
  if (!mesh.is_serial())
    throw std::runtime_error("faults: the mesh must be held whole on every rank");
  if (mesh.n_elem() == 0)
    throw std::runtime_error("faults: a mesh of no cells");
  for (const auto * n : mesh.node_ptr_range())
    if (!std::isfinite(n->norm()))
      throw std::runtime_error("faults: node " + std::to_string(n->id()) + " has a coordinate that is not a number");

  MeshReport r;
  r.smallest_scaled_jacobian = std::numeric_limits<Real>::infinity();
  const auto dim = (*mesh.elements_begin())->dim();
  std::set<dof_id_type> used;
  for (const auto * e : mesh.element_ptr_range())
    {
      const Real j = scaled_jacobian(*e);
      if (e->dim() != dim)
        throw std::runtime_error("faults: cells of two and of three dimensions in one mesh");
      for (unsigned int n = 0; n < e->n_nodes(); ++n)
        {
          used.insert(e->node_id(n));
          if (dim == 2 && e->point(n)(2) != 0)
            throw std::runtime_error("faults: node " + std::to_string(e->node_id(n)) + " of a 2D mesh is off z = 0");
        }
      if (j < r.smallest_scaled_jacobian)
        r.smallest_scaled_jacobian = j, r.smallest_at = e->id();
      if (!(j > flat))
        r.faults.push_back(
            {j < -flat ? FaultKind::inverted_cell : FaultKind::flat_cell, {e->id()}, 0, {}, e->vertex_average()});
    }

  for (const auto & [key, side] : sides_of(mesh))
    {
      const auto add = [&](FaultKind kind) {
        r.faults.push_back(
            {kind, side.cells, side.side, {}, mesh.elem_ref(side.cells[0]).side_ptr(side.side)->vertex_average()});
      };
      if (side.cells.size() == 1)
        {
          ++r.boundary_sides;
          if (side.sets.empty())
            add(FaultKind::boundary_side_no_set);
          if (side.sets.size() > 1)
            add(FaultKind::boundary_side_many_sets);
        }
      else if (!side.sets.empty())
        add(FaultKind::interior_side_in_set);
      if (side.cells.size() > 2)
        add(FaultKind::crowded_side);
    }

  for (const auto & [a, b] : coincident(mesh))
    r.faults.push_back({FaultKind::coincident_nodes, {}, 0, {a, b}, mesh.point(a)});
  for (const auto * n : mesh.node_ptr_range())
    if (!used.count(n->id()))
      r.faults.push_back({FaultKind::unused_node, {}, 0, {n->id()}, *n});
  return r;
}

} // namespace meshgen
