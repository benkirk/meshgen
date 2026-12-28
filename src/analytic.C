#include "analytic.h"

#include "libmesh/boundary_info.h"
#include "libmesh/elem.h"
#include "libmesh/mesh_base.h"
#include "libmesh/node.h"

#include <cmath>
#include <stdexcept>
#include <string>

namespace meshgen
{

using libMesh::dof_id_type;
using libMesh::Point;
using libMesh::Real;

namespace
{

constexpr Real pi = 3.14159265358979323846;

void start(libMesh::MeshBase & mesh, unsigned int dim, unsigned int columns)
{
  if (mesh.n_nodes() != 0)
    throw std::invalid_argument("the mesh to build into is not empty");
  if (columns < 1)
    throw std::invalid_argument("a mesh has at least one column");
  mesh.allow_renumbering(false);
  mesh.set_mesh_dimension(dim);
  mesh.set_spatial_dimension(dim);
}

void add_cell(libMesh::MeshBase & mesh, libMesh::ElemType type, dof_id_type id, const std::vector<dof_id_type> & nodes)
{
  auto cell = libMesh::Elem::build(type);
  cell->set_id(id);
  auto * e = mesh.add_elem(std::move(cell));
  for (unsigned int n = 0; n < nodes.size(); ++n)
    e->set_node(n, mesh.node_ptr(nodes[n]));
}

void finish(libMesh::MeshBase & mesh, unsigned int ends)
{
  auto & sets = mesh.get_boundary_info();
  sets.sideset_name(wall_side) = "wall";
  sets.sideset_name(outer_side) = "outer";
  for (unsigned int i = 0; i < ends; ++i)
    sets.sideset_name(first_end + i) = "end_" + std::to_string(i + 1);
  mesh.prepare_for_use();
}

} // namespace

std::vector<Real> Layers::radii() const
{
  const Real depth = outer - inner;
  if (!(inner > 0) || !(depth > 0) || number < 1 || !(first >= 0) || !(first < depth || number == 1))
    throw std::invalid_argument("layers: 0 < inner < outer, one layer or more, a first cell lower than the depth");
  std::vector<Real> r{inner};
  if (first == 0 || number == 1)
    {
      for (unsigned int j = 1; j < number; ++j)
        r.push_back(inner + depth * j / number);
    }
  else
    {
      // the factor g for which first (1 + g + ... + g^(number - 1)) is the depth, by bisection: the sum grows with g
      const auto sum = [&](Real g) {
        Real s = 0;
        for (unsigned int j = 0; j < number; ++j)
          s = s * g + first;
        return s;
      };
      Real low = 0, high = 1;
      while (sum(high) < depth)
        high *= 2;
      for (int k = 0; k < 200; ++k)
        (sum((low + high) / 2) < depth ? low : high) = (low + high) / 2;
      Real h = first, up = 0;
      for (unsigned int j = 1; j < number; ++j, h *= low)
        r.push_back(inner + (up += h));
    }
  r.push_back(outer);
  return r;
}

void build_annulus(libMesh::MeshBase & mesh, const Layers & layers, unsigned int columns, libMesh::ElemType type)
{
  if (type != libMesh::QUAD4 && type != libMesh::QUAD9)
    throw std::invalid_argument("an annulus is of QUAD4 or QUAD9");
  start(mesh, 2, columns);
  const auto r = layers.radii();
  const unsigned int p = type == libMesh::QUAD9 ? 2 : 1, ni = p * columns, nj = p * layers.number;
  // i goes with the clock, from the y axis to the x axis, so that (along the arc, outward) is right-handed
  const auto node = [&](unsigned int i, unsigned int j) -> dof_id_type { return i + j * (ni + 1); };
  for (unsigned int j = 0; j <= nj; ++j)
    {
      const Real radius = j % p ? (r[j / p] + r[j / p + 1]) / 2 : r[j / p];
      for (unsigned int i = 0; i <= ni; ++i)
        {
          const Real a = pi / 2 * i / ni;
          mesh.add_point(Point(i == 0 ? 0 : radius * std::sin(a), i == ni ? 0 : radius * std::cos(a)), node(i, j));
        }
    }
  auto & sets = mesh.get_boundary_info();
  for (unsigned int j = 0; j < layers.number; ++j)
    for (unsigned int i = 0; i < columns; ++i)
      {
        const auto n = [&](unsigned int a, unsigned int b) { return node(p * i + a, p * j + b); };
        const dof_id_type id = i + j * columns;
        if (p == 1)
          add_cell(mesh, type, id, {n(0, 0), n(1, 0), n(1, 1), n(0, 1)});
        else
          add_cell(mesh, type, id,
                   {n(0, 0), n(2, 0), n(2, 2), n(0, 2), n(1, 0), n(2, 1), n(1, 2), n(0, 1), n(1, 1)});
        const auto * e = mesh.elem_ptr(id);
        if (j == 0)
          sets.add_side(e, 0, wall_side);
        if (j + 1 == layers.number)
          sets.add_side(e, 2, outer_side);
        if (i == 0)
          sets.add_side(e, 3, first_end);
        if (i + 1 == columns)
          sets.add_side(e, 1, first_end + 1);
      }
  finish(mesh, 2);
}

void build_shell(libMesh::MeshBase & mesh, const Layers & layers, unsigned int columns)
{
  start(mesh, 3, columns);
  const auto r = layers.radii();
  const unsigned int n1 = columns + 1;
  const auto node = [&](unsigned int i, unsigned int j, unsigned int k) -> dof_id_type { return i + n1 * (j + n1 * k); };
  // equal angles about the y and the z axis, and opposite ones exactly opposite
  const auto slope = [&](unsigned int i) { return std::tan(pi / 4 * (2. * i - columns) / columns); };
  for (unsigned int k = 0; k <= layers.number; ++k)
    for (unsigned int j = 0; j <= columns; ++j)
      for (unsigned int i = 0; i <= columns; ++i)
        {
          const Point along(1, slope(i), slope(j));
          mesh.add_point(along * (r[k] / along.norm()), node(i, j, k));
        }
  auto & sets = mesh.get_boundary_info();
  for (unsigned int k = 0; k < layers.number; ++k)
    for (unsigned int j = 0; j < columns; ++j)
      for (unsigned int i = 0; i < columns; ++i)
        {
          const dof_id_type id = i + columns * (j + columns * k);
          add_cell(mesh, libMesh::HEX8, id,
                   {node(i, j, k), node(i + 1, j, k), node(i + 1, j + 1, k), node(i, j + 1, k), node(i, j, k + 1),
                    node(i + 1, j, k + 1), node(i + 1, j + 1, k + 1), node(i, j + 1, k + 1)});
          const auto * e = mesh.elem_ptr(id);
          // libMesh's sides of a HEX8: 0 below, 1 at least j, 2 at most i, 3 at most j, 4 at least i, 5 above
          if (k == 0)
            sets.add_side(e, 0, wall_side);
          if (k + 1 == layers.number)
            sets.add_side(e, 5, outer_side);
          if (i == 0)
            sets.add_side(e, 4, first_end);
          if (i + 1 == columns)
            sets.add_side(e, 2, first_end + 1);
          if (j == 0)
            sets.add_side(e, 1, first_end + 2);
          if (j + 1 == columns)
            sets.add_side(e, 3, first_end + 3);
        }
  finish(mesh, 4);
}

} // namespace meshgen
