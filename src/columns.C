#include "columns.h"

#include "libmesh/boundary_info.h"
#include "libmesh/elem.h"
#include "libmesh/mesh_base.h"
#include "libmesh/node.h"

#include <algorithm>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>

namespace meshgen
{

using libMesh::dof_id_type;
using libMesh::Point;
using libMesh::Real;

std::vector<Real> fractions(unsigned int number, Real first)
{
  if (number < 1 || !(first >= 0) || !(first < 1 || number == 1))
    throw std::invalid_argument("fractions: one step or more, the first of them from 0 to less than 1");
  std::vector<Real> f{0};
  if (first == 0 || number == 1)
    {
      for (unsigned int j = 1; j < number; ++j)
        f.push_back(Real(j) / number);
    }
  else
    {
      // the factor g for which first (1 + g + ... + g^(number - 1)) is 1, by bisection: the sum grows with g
      const auto sum = [&](Real g) {
        Real s = 0;
        for (unsigned int j = 0; j < number; ++j)
          s = s * g + first;
        return s;
      };
      Real low = 0, high = 1;
      while (sum(high) < 1)
        high *= 2;
      for (int k = 0; k < 200; ++k)
        (sum((low + high) / 2) < 1 ? low : high) = (low + high) / 2;
      Real step = first, up = 0;
      for (unsigned int j = 1; j < number; ++j, step *= low)
        f.push_back(up += step);
    }
  f.push_back(1);
  return f;
}

void name_sides(libMesh::MeshBase & mesh, unsigned int ends)
{
  auto & sets = mesh.get_boundary_info();
  sets.sideset_name(wall_side) = "wall";
  sets.sideset_name(outer_side) = "outer";
  for (unsigned int i = 0; i < ends; ++i)
    sets.sideset_name(first_end + i) = "end_" + std::to_string(i + 1);
}

void connect(libMesh::MeshBase & mesh, const Columns & columns, libMesh::ElemType type, const SideNumbers & numbers)
{
  std::set<libMesh::boundary_id_type> all{numbers.wall, numbers.outer, numbers.first, numbers.last};
  std::size_t wanted = 4;
  if (numbers.ahead > 0)
    all.insert(numbers.axis), wanted = numbers.first == numbers.outer ? 4 : 5;
  if (all.size() != wanted)
    throw std::invalid_argument("a mesh's four side sets need four numbers, and an axis ahead of the body one more");
  if (type != libMesh::QUAD4 && type != libMesh::QUAD9)
    throw std::invalid_argument("a layered mesh in the plane is of QUAD4 or QUAD9");
  const unsigned int p = type == libMesh::QUAD9 ? 2 : 1, steps = columns.closed ? columns.across : columns.across - 1;
  if (columns.across < (columns.closed ? 3 * p : p + 1) || columns.up < p + 1 || steps % p || (columns.up - 1) % p)
    throw std::invalid_argument("columns and layers do not make whole cells");
  if (numbers.ahead % p || numbers.ahead >= steps || (numbers.ahead > 0 && columns.closed))
    throw std::invalid_argument("the axis ahead of the body is of whole cells, and not all of the wall");
  const unsigned int ni = steps / p, nj = (columns.up - 1) / p;
  auto & sets = mesh.get_boundary_info();
  for (unsigned int j = 0; j < nj; ++j)
    for (unsigned int i = 0; i < ni; ++i)
      {
        const auto n = [&](unsigned int a, unsigned int b) {
          return mesh.node_ptr(columns.node((p * i + a) % columns.across, p * j + b));
        };
        auto cell = libMesh::Elem::build(type);
        cell->set_id(i + dof_id_type(ni) * j);
        auto * e = mesh.add_elem(std::move(cell));
        const unsigned int corner[4][2] = {{0, 0}, {p, 0}, {p, p}, {0, p}};
        for (unsigned int k = 0; k < 4; ++k)
          e->set_node(k, n(corner[k][0], corner[k][1]));
        if (p == 2)
          {
            const unsigned int middle[5][2] = {{1, 0}, {2, 1}, {1, 2}, {0, 1}, {1, 1}};
            for (unsigned int k = 0; k < 5; ++k)
              e->set_node(4 + k, n(middle[k][0], middle[k][1]));
          }
        if (j == 0)
          sets.add_side(e, 0, p * i < numbers.ahead ? numbers.axis : numbers.wall);
        if (j + 1 == nj)
          sets.add_side(e, 2, numbers.outer);
        if (!columns.closed && i == 0)
          sets.add_side(e, 3, numbers.first);
        if (!columns.closed && i + 1 == ni)
          sets.add_side(e, 1, numbers.last);
      }
  sets.sideset_name(numbers.wall) = "wall";
  if (!columns.closed)
    sets.sideset_name(numbers.first) = "end_1", sets.sideset_name(numbers.last) = "end_2";
  if (numbers.ahead > 0)
    sets.sideset_name(numbers.axis) = "axis";
  sets.sideset_name(numbers.outer) = "outer";
  mesh.prepare_for_use();
}

Columns build_columns(libMesh::MeshBase & mesh, const std::vector<Point> & wall, const std::vector<Point> & outer,
                      const std::vector<Real> & heights, libMesh::ElemType type, bool closed)
{
  if (mesh.n_nodes() != 0)
    throw std::invalid_argument("the mesh to build into is not empty");
  if (wall.size() != outer.size())
    throw std::invalid_argument("a column needs a point on the wall and one on the outer surface");
  if (heights.size() < 2 || heights.front() != 0 || heights.back() != 1)
    throw std::invalid_argument("the layers' heights go from 0 to 1");
  mesh.allow_renumbering(false);
  mesh.set_mesh_dimension(2);
  mesh.set_spatial_dimension(2);
  const Columns columns{static_cast<unsigned int>(wall.size()), static_cast<unsigned int>(heights.size()), closed};
  for (unsigned int j = 0; j < columns.up; ++j)
    for (unsigned int i = 0; i < columns.across; ++i)
      mesh.add_point(j + 1 == columns.up ? outer[i] : Point(wall[i] + (outer[i] - wall[i]) * heights[j]),
                     columns.node(i, j));
  connect(mesh, columns, type);
  return columns;
}

std::vector<OnColumn> on_columns(const libMesh::MeshBase & mesh, const std::vector<libMesh::boundary_id_type> & wall)
{
  std::vector<OnColumn> on(mesh.max_node_id());
  std::vector<std::pair<const libMesh::Elem *, unsigned int>> layer, next; // cells, each with its side toward the wall
  for (const auto & [cell, side, id] : mesh.get_boundary_info().build_side_list())
    if (std::find(wall.begin(), wall.end(), id) != wall.end())
      layer.emplace_back(mesh.elem_ptr(cell), side);
  for (const auto & [e, side] : layer)
    for (const auto k : e->nodes_on_side(side))
      on[e->node_id(k)].foot = e->node_id(k);
  for (unsigned int above = 1; !layer.empty(); ++above, layer.swap(next), next.clear())
    for (const auto & [e, side] : layer)
      {
        if (e->type() != libMesh::QUAD4 && e->type() != libMesh::HEX8)
          throw std::invalid_argument("cell " + std::to_string(e->id()) + ": columns are followed through QUAD4 and HEX8 only");
        for (const auto k : e->edge_index_range())
          {
            const auto ends = e->nodes_on_edge(k);
            const bool first = e->is_node_on_side(ends[0], side);
            if (first == e->is_node_on_side(ends[1], side))
              continue; // along the layer, or on the one above
            const auto below = e->node_id(ends[first ? 0 : 1]), here = e->node_id(ends[first ? 1 : 0]);
            const OnColumn found{on[below].length + (mesh.point(here) - mesh.point(below)).norm(), above, on[below].foot};
            if (on[here].foot == libMesh::DofObject::invalid_id)
              on[here] = found;
            else if (on[here].foot != found.foot || on[here].layer != above)
              throw std::invalid_argument("node " + std::to_string(here) + ": two columns from the wall meet here");
          }
        const auto far = e->opposite_side(side);
        if (const auto * beyond = e->neighbor_ptr(far))
          next.emplace_back(beyond, beyond->which_neighbor_am_i(e));
      }
  return on;
}

} // namespace meshgen
