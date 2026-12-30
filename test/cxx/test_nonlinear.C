// The smoothed eikonal in its own unknown (bars S2 and S3 of docs/SPRINT-eikonal.md): against the linear form's exact fields where its smoothing has one length, against y over a flat wall whatever
// the smoothing, and against the equation along one radius, solved finely, where the smoothing grows with the distance.
//
// The Jacobian is held against differences by PETSc, with -nonlinear_snes_test_jacobian: it prints how far they are apart, and test/cxx/CMakeLists.txt has ctest read that.

#include "check.h"
#include "exact.h"
#include "field.h"
#include "nonlinear.h"
#include "recover.h"
#include "shapes.h"

#include "libmesh/boundary_info.h"
#include "libmesh/elem.h"
#include "libmesh/node.h"

#include <cstdio>

using namespace libMesh;
using namespace meshgen;

namespace
{

const char * name(ElemType type) { return type == HEX8 ? "HEX8" : type == QUAD9 ? "QUAD9" : "QUAD4"; }

std::vector<boundary_id_type> all_but(const MeshBase & mesh, boundary_id_type wall)
{
  std::vector<boundary_id_type> others;
  for (const auto set : mesh.get_boundary_info().get_side_boundary_ids())
    if (set != wall)
      others.push_back(set);
  return others;
}

/// On a circle's or a sphere's radius from 1 to 2, the wall at 1 and a slope of 1 at 2: p' = (p^2 - 1) / e - m p / r with p = d' and e as `reach` says. A miss in p grows outwards, so it goes
/// inwards from a guess of d(2), which is halved in on until d(1) = 0. By Runge and Kutta's fourth order.
struct AlongRadius
{
  int m;
  Reach reach;
  int steps = 40000;
  std::vector<double> d;

  double inwards(double top)
  {
    d.assign(steps + 1, 0);
    double r = 2, y = top, p = 1;
    const double h = -1. / steps;
    const auto turn = [&](double r, double y, double p) { return (p * p - 1) / std::hypot(reach.floor, reach.growth * y) - m * p / r; };
    d[steps] = y;
    for (int k = steps; k > 0; --k, r += h)
      {
        const double y1 = p, p1 = turn(r, y, p), y2 = p + h / 2 * p1, p2 = turn(r + h / 2, y + h / 2 * y1, p + h / 2 * p1), y3 = p + h / 2 * p2,
                     p3 = turn(r + h / 2, y + h / 2 * y2, p + h / 2 * p2), y4 = p + h * p3, p4 = turn(r + h, y + h * y3, p + h * p3);
        y += h / 6 * (y1 + 2 * y2 + 2 * y3 + y4), p += h / 6 * (p1 + 2 * p2 + 2 * p3 + p4);
        d[k - 1] = y;
      }
    return y;
  }
  AlongRadius(int dim, const Reach & reach) : m(dim - 1), reach(reach)
  {
    double low = 1, high = 1.5;
    for (int k = 0; k < 50; ++k)
      (inwards((low + high) / 2) < 0 ? low : high) = (low + high) / 2;
  }
  double at(double r) const
  {
    const double t = std::min(std::max((r - 1) * steps, 0.), steps - 1e-9);
    const int k = int(t);
    return d[k] + (t - k) * (d[k + 1] - d[k]);
  }
};

/// d's error over a sequence of meshes that halve, and its orders: root mean square, against `bar`.
template <class Build, class Off>
void orders(const Parallel::Communicator & comm, const char * what, ElemType type, const std::vector<int> & numbers, const Build & build_and_solve, const Off & exact)
{
  double before = 0;
  for (std::size_t k = 0; k < numbers.size(); ++k)
    {
      ReplicatedMesh mesh(comm);
      const Solved solved = build_and_solve(mesh, numbers[k]);
      double mean = 0, most = 0;
      for (const auto * node : mesh.node_ptr_range())
        {
          const double off = solved.field[node->id()] - exact(*node);
          mean += off * off / mesh.n_nodes(), most = std::max(most, std::abs(off));
        }
      mean = std::sqrt(mean);
      std::printf("  %-6s %-24s %4d: d off by %9.3g, at most %9.3g, in %d steps", name(type), what, numbers[k], mean, most, solved.steps);
      if (k)
        {
          const double order = std::log(before / mean) / std::log(double(numbers[k]) / numbers[k - 1]);
          std::printf("; order %.2f", order);
          CHECK(type == QUAD9 ? order >= 3 : std::abs(order - 2) <= 0.2);
        }
      std::printf("\n");
      CHECK(solved.steps <= 10);
      before = mean;
    }
}

std::vector<int> sizes(ElemType type) { return type == HEX8 ? std::vector<int>{16, 24, 32} : type == QUAD9 ? std::vector<int>{64, 128, 256} : std::vector<int>{32, 64, 128, 256}; }

void the_jacobian(const Parallel::Communicator & comm)
{
  if (!on_command_line("-nonlinear_snes_test_jacobian"))
    std::cout << "  without -nonlinear_snes_test_jacobian the Jacobian is not looked at" << std::endl;
  for (const auto type : cell_types)
    {
      ReplicatedMesh mesh(comm);
      build(mesh, type, {1, 2, 3, 0}, 3);
      const auto exact = wall_distance(mesh, {wall_side});
      const auto solved = solve_eikonal(mesh, {0.2, 0.5}, exact, {wall_side}, all_but(mesh, wall_side));
      CHECK(solved.steps >= 2);
    }
}

void a_constant_reach(const Parallel::Communicator & comm)
{
  const double e = 0.25;
  for (const auto type : cell_types)
    for (const int shape : {0, 1, 2}) // flat, wall inside, wall outside, and no flux through the other side
      {
        const boundary_id_type wall = shape == 0 ? 0 : shape == 1 ? wall_side : outer_side;
        const Smoothing field{shape == 0 ? 1 : type == HEX8 ? 3 : 2, e, shape == 2 ? 2. : 1., shape == 2 ? 1. : 2.};
        orders(comm, shape == 0 ? "flat" : shape == 1 ? "wall inside" : "wall outside", type, sizes(type),
               [&](ReplicatedMesh & mesh, int n) {
                 if (shape == 0)
                   build_waved(mesh, type, type == HEX8 ? n / 2 : n / 4, type == HEX8 ? n : n / 4);
                 else
                   build_uneven(mesh, type, n, type == HEX8 ? n : n / 4);
                 return solve_eikonal(mesh, {e, 0}, wall_distance(mesh, {wall}), {wall}, {}, {}, solver_for(comm));
               },
               [&](const Point & p) { return field.d(shape == 0 ? p(type == HEX8 ? 2 : 1) : p.norm()); });
      }
}

void a_flat_wall(const Parallel::Communicator & comm)
{
  // y is the answer whatever the reach, and it is among the cells' own functions. With one length nothing is left but round-off; where e is a square root the points of the quadrature leave
  // an error, which has to go at the cells' order or faster, from the first mesh to the second. From a guess that is not the answer
  for (const auto type : cell_types)
    for (const double lean : {0., 0.5})
      for (const Reach & reach : {Reach{0.25, 0}, Reach{0.2, 0.5}, Reach{0.2, 1}})
        {
          const int high = type == HEX8 ? 2 : 1;
          double before = 0;
          for (const int n : type == HEX8 ? std::vector<int>{8, 24} : std::vector<int>{16, 64})
            {
              ReplicatedMesh mesh(comm);
              build_tilted(mesh, type, n, n, std::tan(pi / 3), lean);
              FromWall up{std::vector<Real>(mesh.max_node_id()), std::vector<Point>(mesh.max_node_id(), Point(0, high == 1, high == 2))};
              for (const auto * node : mesh.node_ptr_range())
                up.distance[node->id()] = (*node)(high) * (1 + 0.1 * std::sin(3 * (*node)(0)));
              const auto solved = solve_eikonal(mesh, reach, up, {0}, all_but(mesh, 0));
              double off = 0;
              for (const auto * node : mesh.node_ptr_range())
                off = std::max(off, std::abs(solved.field[node->id()] - (*node)(high)));
              std::printf("  %-6s ends at %4.1f degrees, reach %4.2f and %3.1f d, %2d: d off by at most %8.2g, in %d steps\n", name(type), std::atan(lean) * 180 / pi, reach.floor, reach.growth, n, off,
                          solved.steps);
              CHECK(reach.growth > 0 ? before == 0 || off < before / (type == QUAD9 ? 64 : type == QUAD4 ? 16 : 9) : off < 1e-10);
              before = off;
            }
        }
}

void a_growing_reach(const Parallel::Communicator & comm)
{
  // the solution along a radius first: with one length it is the linear form's, with a slope of 1 outside, whose field is known: by K0 and I0, and here by its equation's own check, that halving the steps changes nothing
  for (const int dim : {2, 3})
    {
      AlongRadius one(dim, {0.1, 0.5});
      AlongRadius half = one;
      half.steps = one.steps / 2;
      CHECK(std::abs(half.inwards(one.d.back())) < 1e-9);
    }
  for (const auto type : cell_types)
    for (const Reach & reach : {Reach{0.25, 0}, Reach{0.1, 0.5}})
      {
        const AlongRadius line(type == HEX8 ? 3 : 2, reach);
        orders(comm, reach.growth > 0 ? "0.1, and half of d" : "0.25, a slope outside", type, sizes(type),
               [&](ReplicatedMesh & mesh, int n) {
                 build_uneven(mesh, type, n, type == HEX8 ? n : n / 4);
                 return solve_eikonal(mesh, reach, wall_distance(mesh, {wall_side}), {wall_side}, all_but(mesh, wall_side));
               },
               [&](const Point & p) { return line.at(p.norm()); });
      }
  for (const Reach & reach : {Reach{0.1, 0.5}, Reach{0.02, 0.02}}) // the same field by multigrid, and where the equation is mostly transport too
    for (const auto type : cell_types)
      {
        ReplicatedMesh mesh(comm);
        build_uneven(mesh, type, type == HEX8 ? 16 : 64, 16);
        const auto exact = wall_distance(mesh, {wall_side});
        const auto one = solve_eikonal(mesh, reach, exact, {wall_side}, all_but(mesh, wall_side)), other = solve_eikonal(mesh, reach, exact, {wall_side}, all_but(mesh, wall_side), {}, Solver::multigrid);
        double off = 0;
        for (std::size_t n = 0; n < one.field.size(); ++n)
          off = std::max(off, std::abs(one.field[n] - other.field[n]));
        std::printf("  %-6s reach %.2f and %.2f d, by multigrid and by a direct solve: apart by at most %.2g; %d and %d steps\n", name(type), reach.floor, reach.growth, off, other.steps, one.steps);
        CHECK(off < 1e-10);
      }
}

/// The p form's field between radii 1 (the wall) and 2, dim 2 or 3: the integral of ((2^n - t^n) / (n t^(n-1)))^(1/(p-1)) from 1 to r. With t = 2 - x^(p-1) nothing in it is singular; by Simpson's rule.
double p_exact(double r, int n, double p)
{
  const double high = 1, low = std::pow(std::max(2 - r, 0.), 1 / (p - 1));
  const auto f = [&](double x) {
    const double t = 2 - std::pow(x, p - 1);
    double sum = 0; // (2^n - t^n) / (2 - t), and its last factor x^(p-1) taken out
    for (int k = 0; k < n; ++k)
      sum += std::pow(2., k) * std::pow(t, n - 1 - k);
    return std::pow(sum / (n * std::pow(t, n - 1)), 1 / (p - 1)) * x * (p - 1) * std::pow(x, p - 2);
  };
  const int pieces = 2000;
  const double h = (high - low) / pieces;
  double sum = f(low) + f(high);
  for (int k = 1; k < pieces; ++k)
    sum += (k % 2 ? 4 : 2) * f(low + k * h);
  return sum * h / 3;
}

void the_p_form(const Parallel::Communicator & comm)
{
  for (const double r : {1., 1.3, 1.9, 2.}) // the integral itself, at p = 2 against B4's closed forms
    {
      CHECK(std::abs(p_exact(r, 2, 2) - ((1 - r * r) / 4 + 2 * std::log(r))) < 1e-10);
      CHECK(std::abs(p_exact(r, 3, 2) - ((1 - r * r) / 6 + 8. / 3 * (1 - 1 / r))) < 1e-10);
    }
  for (const auto type : cell_types)
    {
      std::vector<double> before(3);
      for (const int n : type == HEX8 ? std::vector<int>{8, 12, 16} : std::vector<int>{32, 64, 128})
        {
          ReplicatedMesh mesh(comm);
          build_uneven(mesh, type, n, type == HEX8 ? n : n / 4);
          const auto poisson = solve_poisson(mesh, {wall_side});
          auto last = wall_distance(mesh, {wall_side}).distance; // not Poisson's field, which p = 2 is to find
          int k = 0;
          for (const double p : {2., 4., 8.})
            {
              const auto solved = solve_p_form(mesh, p, {wall_side}, last);
              last = solved.field;
              double mean = 0, apart = 0;
              for (const auto * node : mesh.node_ptr_range())
                mean += std::pow(last[node->id()] - p_exact(node->norm(), type == HEX8 ? 3 : 2, p), 2) / mesh.n_nodes(), apart = std::max(apart, std::abs(last[node->id()] - poisson[node->id()]));
              mean = std::sqrt(mean);
              std::printf("  %-6s p = %g, %3d: phi off by %9.3g, in %d steps", name(type), p, n, mean, solved.steps);
              if (p == 2)
                {
                  std::printf(", from Poisson's by %.2g", apart);
                  CHECK(apart < 1e-10 && solved.steps > 0);
                }
              if (before[k] > 0)
                {
                  std::printf("; %.2f of the last mesh's", mean / before[k]);
                  CHECK(mean < before[k]);
                }
              std::printf("\n");
              before[k++] = mean;
            }
        }
    }
}

void nothing_to_do(const Parallel::Communicator & comm)
{
  // a guess that is the answer comes back as it is, by either solver: with multigrid hypre once brought the program down here
  ReplicatedMesh mesh(comm);
  build_uneven(mesh, HEX8, 12, 12);
  const auto exact = wall_distance(mesh, {wall_side});
  const auto outer = all_but(mesh, wall_side);
  const auto first = solve_eikonal(mesh, {0.1, 0.5}, exact, {wall_side}, outer);
  for (const auto how : {Solver::direct, Solver::multigrid})
    {
      const auto again = solve_eikonal(mesh, {0.1, 0.5}, exact, {wall_side}, outer, first.field, how);
      CHECK(first.steps > 0 && again.steps == 0 && again.field == first.field);
    }
}

// The nonlinear solves on several ranks: the field of one rank's direct solve, whole on every rank, also where the equation is mostly transport and multigrid smooths by an incomplete factorisation
void several_ranks(const Parallel::Communicator & comm)
{
  const Parallel::Communicator self(MPI_COMM_SELF);
  for (const auto type : cell_types)
    {
      ReplicatedMesh mesh(comm), whole(self);
      for (auto * m : {&mesh, &whole})
        build_uneven(*m, type, type == HEX8 ? 16 : 64, 16);
      const auto outer = all_but(mesh, wall_side);
      const auto exact = wall_distance(mesh, {wall_side});
      const auto look = [&](const std::string & what, const Solved & ours, const Solved & alone) {
        double off = 0;
        for (std::size_t n = 0; n < alone.field.size(); ++n)
          off = std::max(off, std::abs(ours.field[n] - alone.field[n]));
        std::printf("  %-6s %-22s %u ranks: from one rank's direct solve by at most %8.2g; %d and %d steps\n", name(type), what.c_str(), comm.size(), off, ours.steps, alone.steps);
        CHECK(off < 1e-10);
        CHECK(same_everywhere(comm, ours.field));
      };
      for (const Reach & reach : {Reach{0.25, 0}, Reach{0.1, 0.5}, Reach{0.02, 0.02}})
        {
          const auto ours = solve_eikonal(mesh, reach, exact, {wall_side}, outer, {}, Solver::multigrid);
          look("reach " + std::to_string(reach.floor).substr(0, 4) + ", " + std::to_string(reach.growth).substr(0, 4) + " d", ours, solve_eikonal(whole, reach, exact, {wall_side}, outer));
          const auto again = solve_eikonal(mesh, reach, exact, {wall_side}, outer, ours.field, Solver::multigrid);
          CHECK(again.steps <= 1 && same_everywhere(comm, again.field)); // a guess that is the answer
        }
      auto ours = exact.distance, alone = exact.distance;
      for (const double p : {2., 4.})
        {
          const auto a = solve_p_form(mesh, p, {wall_side}, ours, 0.01, Solver::multigrid), b = solve_p_form(whole, p, {wall_side}, alone);
          look("p = " + std::to_string(int(p)), a, b);
          ours = a.field, alone = b.field;
          if (type == QUAD9)
            break; // at p = 4 the fifth step or so needs more than the 200 iterations of GMRES it is given, on one rank too
        }
      CHECK(comm.size() == 1 || refuses([&] { solve_eikonal(mesh, {0.1, 0}, exact, {wall_side}, outer); }, "ask for Solver::multigrid"));
    }
}

void refusals(const Parallel::Communicator & comm)
{
  ReplicatedMesh mesh(comm), unprepared(comm);
  build(mesh, QUAD4, {1, 2, 4, 0}, 4);
  const auto exact = wall_distance(mesh, {wall_side});
  const auto law = [](Real, Real) { return Law(); };
  CHECK(refuses([&] { solve_eikonal(mesh, {0, 0.5}, exact, {wall_side}, {}); }, "over 0"));
  CHECK(refuses([&] { solve_eikonal(mesh, {0.1, -1}, exact, {wall_side}, {}); }, "over 0"));
  CHECK(refuses([&] { solve_eikonal(mesh, {0.1, 0}, exact, {9}, {}); }, "side set"));
  CHECK(refuses([&] { solve_eikonal(mesh, {0.1, 0}, exact, {wall_side}, {9}); }, "no side set 9"));
  CHECK(refuses([&] { solve_p_form(mesh, 1.5, {wall_side}, exact.distance); }, "2 or more"));
  CHECK(refuses([&] { solve_p_form(mesh, 4, {wall_side}, std::vector<Real>(mesh.max_node_id(), 0)); }, "is nothing"));
  CHECK(refuses([&] { p_form_distance({1.}, {}, 4); }, "do not match"));
  CHECK(refuses([&] { solve_nonlinear(mesh, law, {1, 2}, {wall_side}); }, "do not match"));
  CHECK(refuses([&] { solve_nonlinear(mesh, law, exact.distance, {wall_side}, {outer_side}); }, "go together"));
  CHECK(refuses([&] { solve_nonlinear(unprepared, law, {}, {wall_side}); }, "not prepared"));
  const auto eikonal = [](Real, Real s) {
    Law l;
    l.k = 0.2, l.b = s - 1, l.b_s = 1;
    return l;
  };
  CHECK(refuses([&] { solve_nonlinear(mesh, eikonal, std::vector<Real>(mesh.max_node_id(), 0), {wall_side}, {}, {}, Solver::direct, 1); }, "did not converge"));
}

} // namespace

int main(int argc, char ** argv)
{
  return run_tests(argc, argv,
                   {{"the jacobian", the_jacobian}, {"a constant reach", a_constant_reach}, {"a flat wall", a_flat_wall}, {"a growing reach", a_growing_reach}, {"the p form", the_p_form}, {"nothing to do", nothing_to_do}, {"several ranks", several_ranks}, {"refusals", refusals}});
}
