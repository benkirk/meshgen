// The field's strength at the wall two ways: by differences up the columns, as src/field.C takes it, and by a consistent
// projection of the residual, as a flow solver recovers a wall heat flux. The equations of the wall's nodes, left out of the
// solve because the field is given there, have a residual: the charge that each node's shape function sees. The strength is
// the function on the wall, in the elements' own space, that has those charges.
//
// Its running sum along the wall is the conjugate function there, which is set beside a second solve for it.
//
//   bin/dev build/experiments/wall_flux

#include "exact.h"
#include "field.h"
#include "smooth.h"

#include "libmesh/dense_matrix.h"
#include "libmesh/dense_vector.h"
#include "libmesh/elem.h"
#include "libmesh/fe.h"
#include "libmesh/quadrature_gauss.h"
#include "libmesh/replicated_mesh.h"

#include <algorithm>
#include <cstdio>

using namespace libMesh;
using namespace meshgen;

namespace
{

/// The strength at the wall's nodes, and its running sum up to the end of each cell.
struct Wall
{
  std::vector<double> strength, sum;
};

Wall project(const MeshBase & mesh, const Columns & columns, const std::vector<Real> & phi, ElemType type)
{
  const FEType space(type == QUAD9 ? SECOND : FIRST, LAGRANGE);
  const auto cell = FEBase::build(2, space), side = FEBase::build(2, space);
  QGauss in_cell(2, FIFTH), on_side(1, SEVENTH);
  cell->attach_quadrature_rule(&in_cell);
  side->attach_quadrature_rule(&on_side);
  const auto & area = cell->get_JxW();
  const auto & grad = cell->get_dphi();
  const auto & length = side->get_JxW();
  const auto & N = side->get_phi();
  const unsigned int n = columns.across, cells = (n - 1) / (type == QUAD9 ? 2 : 1); // the wall's nodes and cells come first
  DenseMatrix<Real> M(n, n);
  DenseVector<Real> charge(n), q(n);
  for (unsigned int k = 0; k < cells; ++k)
    {
      const Elem & e = mesh.elem_ref(k);
      cell->reinit(&e);
      side->reinit(&e, 0u);
      for (unsigned int a = 0; a < e.n_nodes(); ++a)
        if (const auto row = e.node_id(a); row < n)
          for (unsigned int b = 0; b < e.n_nodes(); ++b)
            {
              for (unsigned int p = 0; p < in_cell.n_points(); ++p)
                charge(row) -= area[p] * (grad[a][p] * grad[b][p]) * phi[e.node_id(b)];
              if (e.node_id(b) < n)
                for (unsigned int p = 0; p < on_side.n_points(); ++p)
                  M(row, e.node_id(b)) += length[p] * N[a][p] * N[b][p];
            }
    }
  M.lu_solve(charge, q);
  Wall wall{{}, {0}};
  for (unsigned int i = 0; i < n; ++i)
    wall.strength.push_back(q(i));
  for (unsigned int k = 0; k < cells; ++k)
    {
      const Elem & e = mesh.elem_ref(k);
      side->reinit(&e, 0u);
      double sum = wall.sum.back();
      for (unsigned int b = 0; b < e.n_nodes(); ++b)
        if (e.node_id(b) < n)
          for (unsigned int p = 0; p < on_side.n_points(); ++p)
            sum += length[p] * N[b][p] * q(e.node_id(b));
      wall.sum.push_back(sum);
    }
  return wall;
}

template <class Shape>
void compare(const Parallel::Communicator & comm, const Shape & shape, const char * what)
{
  for (const auto type : quads)
    {
      std::array<double, 6> before{};
      for (const int n : sizes)
        {
          ReplicatedMesh mesh(comm);
          const auto columns = half(mesh, shape, n, n * 4 / 3, type);
          const auto phi = solve_field(mesh);
          const auto psi = solve_laplace(mesh, {{first_end, [](const Point &) { return 0; }},
                                                {first_end + 1, [](const Point &) { return 1; }}});
          const auto X = places(mesh), G = planes(nodal_gradient(mesh, columns, phi, Beyond::mirrored, Beyond::mirrored));
          auto wall = project(mesh, columns, phi, type);
          if (wall.strength[0] < 0)
            for (auto * v : {&wall.strength, &wall.sum})
              for (auto & x : *v)
                x = -x;

          std::vector<double> exact(1, 0); // the conjugate along the wall
          for (int i = 1; i <= n; ++i)
            exact.push_back(exact.back() + std::abs(shape.across(X[i], X[i - 1])));
          const auto slope = [&](int i, const auto & f) { // over five nodes, of the logarithm, along the wall from 0 to 1
            const auto l = [&](int k) { return std::log(f(k)); };
            return n * ((l(i - 2) - l(i + 2)) / 12 + (l(i + 1) - l(i - 1)) * 2 / 3);
          };
          const auto log_exact = [&](double t) { return std::log(std::abs(shape.grad(shape.wall(t)))); };
          const int p = type == QUAD9 ? 2 : 1;
          std::array<double, 6> off{};
          const auto keep = [&](int k, double d) { off[k] = std::max(off[k], std::abs(d)); };
          for (int i = 0; i <= n; ++i)
            {
              const double g = std::abs(shape.grad(X[i])), h = 1e-4, t = double(i) / n;
              keep(0, std::abs(G[i]) / g - 1);
              keep(1, wall.strength[i] / g - 1);
              if (i >= 2 && i <= n - 2)
                {
                  const double want = (log_exact(t + h) - log_exact(t - h)) / (2 * h);
                  keep(2, slope(i, [&](int k) { return std::abs(G[k]); }) - want);
                  keep(3, slope(i, [&](int k) { return wall.strength[k]; }) - want);
                }
              if (i % p == 0)
                {
                  keep(4, psi[i] - exact[i] / exact[n]);
                  keep(5, wall.sum[i / p] / wall.sum.back() - exact[i] / exact[n]);
                }
            }
          std::printf("%-9s %-11s %3d", what, name(type), n);
          for (int k = 0; k < 6; ++k)
            n == sizes[0] ? std::printf("  %8.2e     ", off[k]) : std::printf("  %8.2e %4.1f", off[k], order(before[k], off[k]));
          std::printf("\n");
          before = off;
        }
    }
}

} // namespace

int main(int argc, char ** argv)
{
  LibMeshInit init(argc, argv);
  std::printf("largest errors at the wall, each with its order. Strength, relative: by differences, by projection. The slope of "
              "its logarithm\nalong the wall: the same two. The conjugate, from 0 to 1: by a second solve, by the running sum\n");
  compare(init.comm(), Circles(), "circles");
  compare(init.comm(), Ellipses(), "ellipses");
  return 0;
}
