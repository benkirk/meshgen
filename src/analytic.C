#include "analytic.h"

#include "libmesh/boundary_info.h"
#include "libmesh/elem.h"
#include "libmesh/mesh_base.h"
#include "libmesh/node.h"

#include <cmath>
#include <stdexcept>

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

} // namespace

std::vector<Real> Layers::radii() const
{
  const Real depth = outer - inner;
  if (!(inner > 0) || !(depth > 0) || number < 1 || !(first >= 0) || !(first < depth || number == 1))
    throw std::invalid_argument("layers: 0 < inner < outer, one layer or more, a first cell lower than the depth");
  auto r = fractions(number, number == 1 ? 0 : first / depth);
  for (auto & x : r)
    x = inner + depth * x;
  r.back() = outer;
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
  const Columns columns_of{ni + 1, nj + 1};
  for (unsigned int j = 0; j <= nj; ++j)
    {
      const Real radius = j % p ? (r[j / p] + r[j / p + 1]) / 2 : r[j / p];
      for (unsigned int i = 0; i <= ni; ++i)
        {
          const Real a = pi / 2 * i / ni;
          mesh.add_point(Point(i == 0 ? 0 : radius * std::sin(a), i == ni ? 0 : radius * std::cos(a)),
                         columns_of.node(i, j));
        }
    }
  connect(mesh, columns_of, type);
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
  name_sides(mesh, 4);
  mesh.prepare_for_use();
}

} // namespace meshgen
