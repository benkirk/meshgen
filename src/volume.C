#include "volume.h"

#include "columns.h"
#include "faults.h"
#include "field.h"
#include "recover.h"

#include "libmesh/boundary_info.h"
#include "libmesh/elem.h"
#include "libmesh/enum_elem_type.h"
#include "libmesh/mesh_base.h"
#include "libmesh/node.h"
#include "libmesh/replicated_mesh.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace meshgen
{

using libMesh::Point;
using libMesh::Real;

Surface Volume::layer(unsigned int j) const
{
  if (j >= up)
    throw std::invalid_argument("the volume has no such layer");
  Surface s;
  s.points.assign(points.begin() + node(0, j), points.begin() + node(0, j) + columns);
  s.quads = quads;
  return s;
}

void Volume::fill(libMesh::MeshBase & mesh) const
{
  if (mesh.n_nodes() != 0)
    throw std::invalid_argument("the mesh to build into is not empty");
  if (up < 2 || quads.empty() || points.size() != columns * up)
    throw std::invalid_argument("a volume has quads, a layer of cells or more, and a point for each column and layer");
  mesh.allow_renumbering(false);
  mesh.set_mesh_dimension(3);
  mesh.set_spatial_dimension(3);
  for (std::size_t n = 0; n < points.size(); ++n)
    mesh.add_point(points[n], n);
  auto & sets = mesh.get_boundary_info();
  for (unsigned int j = 0; j + 1 < up; ++j)
    for (std::size_t q = 0; q < quads.size(); ++q)
      {
        auto cell = libMesh::Elem::build(libMesh::HEX8);
        cell->set_id(q + quads.size() * j);
        auto * e = mesh.add_elem(std::move(cell));
        for (unsigned int k = 0; k < 4; ++k)
          {
            e->set_node(k, mesh.node_ptr(node(quads[q][k], j)));
            e->set_node(4 + k, mesh.node_ptr(node(quads[q][k], j + 1)));
          }
        if (j == 0)
          sets.add_side(e, 0, wall_side);
        if (j + 2 == up)
          sets.add_side(e, 5, outer_side);
      }
  name_sides(mesh, 0);
  mesh.cache_elem_data();
}

Real way_out(const Shape & shape, const Point & from, const Point & along)
{
  Real in = 0, out = shape.size();
  if (!(shape.beyond(from) < 0))
    throw std::invalid_argument("the way out of a shape starts inside it");
  while (shape.beyond(from + along * out) < 0)
    if (in = out, out *= 2; !(out < 1e6 * shape.size()))
      throw std::invalid_argument("there is no way out of the shape along this vector");
  for (int turn = 0; turn < 200 && out - in > 1e-16 * out; ++turn)
    {
      const Real middle = (in + out) / 2;
      if (middle == in || middle == out)
        break;
      (shape.beyond(from + along * middle) < 0 ? in : out) = middle;
    }
  return (in + out) / 2;
}

Volume straight_columns(const Surface & wall, const Shape & body, const Shape & outer, const std::vector<Real> & heights)
{
  if (heights.size() < 2 || heights.front() != 0 || heights.back() != 1)
    throw std::invalid_argument("the layers' heights go from 0 to 1");
  Volume v;
  v.quads = wall.quads, v.columns = wall.points.size(), v.up = heights.size();
  v.points.resize(v.columns * v.up);
  for (std::size_t i = 0; i < v.columns; ++i)
    {
      const Point & foot = wall.points[i];
      if (!(outer.beyond(foot) < 0))
        throw std::invalid_argument("the wall's node " + std::to_string(i) + " is not inside the outer surface");
      const Point normal = body.normal(foot), end = outer.onto(foot + normal * way_out(outer, foot, normal));
      for (unsigned int j = 0; j < v.up; ++j)
        v.points[v.node(i, j)] = j + 1 == v.up ? end : Point(foot + (end - foot) * heights[j]);
    }
  return v;
}

ShellField::ShellField(const libMesh::Parallel::Communicator & comm, const Surface & wall, const Shape & body, const Shape & outer, const ShellLayers & layers)
  : shell(straight_columns(wall, body, outer, fractions(layers.number, layers.first))), across(neighbours(wall))
{
  libMesh::ReplicatedMesh mesh(comm);
  shell.fill(mesh);
  if (const auto r = look_over(mesh); !r.faults.empty())
    throw std::runtime_error("the shell of straight columns has " + std::to_string(r.faults.size()) + " faults, the first: " + words(r.faults[0].kind));
  mesh.prepare_for_use();
  phi = solve_field(mesh, {wall_side}, {outer_side}, Solver::multigrid);
  const auto gradient = gradient_by_elements(mesh, phi);
  for (std::size_t n = 0; n < shell.points.size(); ++n)
    {
      if (!(gradient[n].norm() > 0))
        throw std::runtime_error("the field has no direction at the shell's node " + std::to_string(n));
      direction.push_back(Point(gradient[n]).unit());
    }
  for (std::size_t i = 0; i < shell.columns; ++i)
    for (const bool above : {false, true})
      {
        const auto n = shell.node(i, above ? shell.up - 1 : 0);
        const Point normal = (above ? outer : body).normal(shell.points[n]);
        Real & off = above ? recovered_off_outer : recovered_off_wall;
        off = std::max(off, degrees_between(direction[n], normal));
        direction[n] = normal;
      }
}

Real degrees_between(const Point & a, const Point & b) { return std::atan2(a.cross(b).norm(), a * b) * 180 / std::acos(Real(-1)); }

} // namespace meshgen
