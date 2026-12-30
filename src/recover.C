#include "recover.h"

#include "libmesh/elem.h"
#include "libmesh/fe.h"
#include "libmesh/mesh_base.h"
#include "libmesh/node.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>

namespace meshgen
{

using libMesh::dof_id_type;
using libMesh::Point;
using libMesh::Real;
using libMesh::RealGradient;

namespace
{

void require(const libMesh::MeshBase & mesh, const std::vector<Real> & phi)
{
  if (phi.size() != mesh.max_node_id())
    throw std::invalid_argument("the field and the mesh do not match");
}

/// The x for which the sum of squares of rows * x - right is the least, by Householder's reflections. The columns are made of length 1
/// first. False if the rows do not fix x.
bool least_squares(std::vector<std::vector<Real>> & rows, std::vector<Real> & right, std::vector<Real> & x)
{
  const std::size_t m = rows.size(), n = x.size();
  if (m < n)
    return false;
  std::vector<Real> length(n);
  for (std::size_t k = 0; k < n; ++k)
    {
      for (const auto & row : rows)
        length[k] = std::hypot(length[k], row[k]);
      if (!(length[k] > 0))
        return false;
      for (auto & row : rows)
        row[k] /= length[k];
    }
  std::vector<Real> diagonal(n), v(m);
  for (std::size_t k = 0; k < n; ++k)
    {
      Real alpha = 0; // the length of what is left of the column
      for (std::size_t i = k; i < m; ++i)
        alpha = std::hypot(alpha, rows[i][k]);
      if (!(alpha > 1e-13))
        return false;
      diagonal[k] = rows[k][k] > 0 ? -alpha : alpha;
      for (std::size_t i = k; i < m; ++i)
        v[i] = rows[i][k];
      v[k] -= diagonal[k];
      const Real half = -diagonal[k] * v[k]; // half of v's square
      const auto reflect = [&](const auto & at) {
        Real dot = 0;
        for (std::size_t i = k; i < m; ++i)
          dot += v[i] * at(i);
        for (std::size_t i = k; i < m; ++i)
          at(i) -= v[i] * (dot / half);
      };
      for (std::size_t c = k + 1; c < n; ++c)
        reflect([&](std::size_t i) -> Real & { return rows[i][c]; });
      reflect([&](std::size_t i) -> Real & { return right[i]; });
    }
  for (std::size_t k = n; k-- > 0;)
    {
      Real sum = right[k];
      for (std::size_t c = k + 1; c < n; ++c)
        sum -= rows[k][c] * x[c];
      x[k] = sum / diagonal[k];
    }
  for (std::size_t k = 0; k < n; ++k)
    x[k] /= length[k];
  return true;
}

} // namespace

std::vector<RealGradient> gradient_by_least_squares(const libMesh::MeshBase & mesh, const std::vector<Real> & phi, Real weight)
{
  require(mesh, phi);
  std::vector<std::vector<dof_id_type>> around(mesh.max_node_id());
  std::vector<bool> quadratic(mesh.max_node_id());
  for (const auto * cell : mesh.active_element_ptr_range())
    for (const auto & node : cell->node_ref_range())
      {
        auto & some = around[node.id()];
        for (const auto & other : cell->node_ref_range())
          if (other.id() != node.id())
            some.push_back(other.id());
        quadratic[node.id()] = quadratic[node.id()] || cell->default_order() == libMesh::SECOND;
      }
  const unsigned int dim = mesh.mesh_dimension();
  std::vector<RealGradient> gradient(mesh.max_node_id());
  std::vector<std::vector<Real>> rows;
  std::vector<Real> right, x;
  for (const auto * node : mesh.node_ptr_range())
    {
      auto & some = around[node->id()];
      if (some.empty())
        continue;
      std::sort(some.begin(), some.end()), some.erase(std::unique(some.begin(), some.end()), some.end());
      const auto from = [&](dof_id_type other) -> Point { return mesh.point(other) - *node; };
      // axes of the node's own, the first toward its nearest neighbour, which in a thin cell is the thin way: so the terms' sizes are apart
      const Point near = from(*std::min_element(some.begin(), some.end(), [&](dof_id_type a, dof_id_type b) { return from(a).norm_sq() < from(b).norm_sq(); })).unit();
      std::array<Point, 3> axis{near, Point(-near(1), near(0)), Point()};
      if (dim == 3)
        {
          const Point least = std::abs(near(0)) < 0.5 ? Point(1, 0, 0) : Point(0, 1, 0);
          axis[1] = near.cross(least).unit(), axis[2] = near.cross(axis[1]);
        }
      rows.clear(), right.clear();
      for (const auto other : some)
        {
          const Point d = from(other);
          const Real w = std::pow(d.norm(), -weight);
          std::vector<Real> row;
          for (unsigned int a = 0; a < dim; ++a)
            row.push_back(w * (d * axis[a]));
          if (quadratic[node->id()])
            for (unsigned int a = 0; a < dim; ++a)
              for (unsigned int b = a; b < dim; ++b)
                row.push_back(w * (d * axis[a]) * (d * axis[b]));
          rows.push_back(std::move(row)), right.push_back(w * (phi[other] - phi[node->id()]));
        }
      // the ways square to the first: nothing but round-off in one of them, and all the neighbours are on a line
      std::array<Real, 3> wide{};
      for (const auto & row : rows)
        for (unsigned int a = 0; a < dim; ++a)
          wide[a] = std::max(wide[a], std::abs(row[a]));
      x.assign(rows[0].size(), 0);
      if (!(std::max(wide[1], wide[2]) > 1e-13 * wide[0]) || !least_squares(rows, right, x))
        throw std::invalid_argument("node " + std::to_string(node->id()) + ": its neighbours do not fix a gradient");
      for (unsigned int a = 0; a < dim; ++a)
        gradient[node->id()].add_scaled(axis[a], x[a]);
    }
  return gradient;
}

std::vector<RealGradient> gradient_by_elements(const libMesh::MeshBase & mesh, const std::vector<Real> & phi)
{
  require(mesh, phi);
  std::map<libMesh::Order, std::unique_ptr<libMesh::FEBase>> elements;
  std::vector<RealGradient> gradient(mesh.max_node_id());
  std::vector<unsigned int> cells(mesh.max_node_id());
  for (const auto * cell : mesh.active_element_ptr_range())
    {
      auto & fe = elements[cell->default_order()];
      if (!fe)
        fe = libMesh::FEBase::build(mesh.mesh_dimension(), libMesh::FEType(cell->default_order(), libMesh::LAGRANGE));
      const auto & by_u = fe->get_dphidxi();
      const auto & by_v = fe->get_dphideta();
      const auto * by_w = cell->dim() == 3 ? &fe->get_dphidzeta() : nullptr;
      std::vector<Point> places;
      for (unsigned int n = 0; n < cell->n_nodes(); ++n)
        places.push_back(cell->master_point(n));
      fe->reinit(cell, &places);
      for (unsigned int n = 0; n < cell->n_nodes(); ++n)
        {
          // the field's slopes in the cell's own coordinates and the tangents, all from the node, so that a constant drops out before it is multiplied.
          // The tangents are inverted as they are: libMesh goes by their products in the plane, and loses twice the digits in a thin cell.
          std::array<Real, 3> slope{};
          std::array<Point, 3> tangent{Point(), Point(), cell->dim() == 3 ? Point() : Point(0, 0, 1)};
          for (unsigned int a = 0; a < cell->n_nodes(); ++a)
            for (unsigned int k = 0; k < cell->dim(); ++k)
              {
                const Real s = (k == 0 ? by_u : k == 1 ? by_v : *by_w)[a][n];
                slope[k] += s * (phi[cell->node_id(a)] - phi[cell->node_id(n)]);
                tangent[k].add_scaled(cell->point(a) - cell->point(n), s);
              }
          const Point across = tangent[1].cross(tangent[2]);
          gradient[cell->node_id(n)] += (across * slope[0] + tangent[2].cross(tangent[0]) * slope[1] + tangent[0].cross(tangent[1]) * slope[2]) / (across * tangent[0]);
          ++cells[cell->node_id(n)];
        }
    }
  for (std::size_t n = 0; n < gradient.size(); ++n)
    if (cells[n])
      gradient[n] /= cells[n];
  return gradient;
}

FromWall poisson_distance(const std::vector<Real> & phi, const std::vector<RealGradient> & gradient)
{
  if (phi.size() != gradient.size())
    throw std::invalid_argument("the field and its gradient do not match");
  FromWall from;
  for (std::size_t n = 0; n < phi.size(); ++n)
    {
      const Real g = gradient[n].norm(), up = std::max(phi[n], Real(0)), root = std::sqrt(g * g + 2 * up);
      from.distance.push_back(root > 0 ? 2 * up / (g + root) : 0); // the same number, without taking one large number from another
      from.direction.push_back(g > 0 ? Point(gradient[n] / g) : Point());
    }
  return from;
}

Smoothed smoothed_distance(const std::vector<Real> & w, const std::vector<RealGradient> & gradient, Real e)
{
  if (w.size() != gradient.size())
    throw std::invalid_argument("the field and its gradient do not match");
  if (!(e > 0))
    throw std::invalid_argument("the smoothing's length must be over 0");
  Smoothed from;
  for (std::size_t n = 0; n < w.size(); ++n)
    {
      const bool there = w[n] > 0;
      const Point down = there ? Point(gradient[n] / -w[n]) : Point(); // over w first: far from the wall the square of w's own gradient is under the smallest number
      const Real g = down.norm();
      from.distance.push_back(there ? 0 - e * std::log(w[n]) : std::numeric_limits<Real>::infinity());
      from.direction.push_back(g > 0 ? Point(down / g) : Point());
      from.lost += !there;
    }
  return from;
}

} // namespace meshgen
