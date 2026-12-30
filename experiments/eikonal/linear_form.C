// linear_form flat|inside|outside quad4|quad9|hex8 SIZE FIRST E[,E...] [TOLERANCE[,TOLERANCE...]] [PETSc's options]: the linear form of the smoothed eikonal, e^2 lap(w) = w,
// against its exact field (step E1 of docs/SPRINT-eikonal.md), for one length e after another on one mesh. The wall is flat, the inner circle or sphere, or the outer one; the gap is 1.
// FIRST: "-" for the tests' askew meshes, SIZE node spacings around and SIZE / 4 up, and for hex8 SIZE cells each way; a number for a ring's quarter or a shell's sixth whose first cell is so tall,
// SIZE spacings up. The direct solve is always made. For each tolerance multigrid solves again, and its d is laid beside the direct one's.
//
// w: its error at a node, largest and root mean square. d: the same, of -e ln w; "at" is where the largest is, as a height over the wall. lost: nodes where w is not over 0, which have no
// d and are left out, and how high the lowest of them is. A cell spans: the most that the exact d changes from one node of a cell to another, over e. Direction: degrees off, root mean square and largest, up to 0.7 from the wall, from the gradient of w and from that of d, by elements and by least squares.

#include "analytic.h"
#include "exact.h"
#include "field.h"
#include "recover.h"
#include "shapes.h"

#include "libmesh/elem.h"
#include "libmesh/petsc_macro.h"

#include <petscsys.h>

#include <chrono>
#include <cstdio>
#include <sstream>
#include <string>

using namespace libMesh;
using namespace meshgen;

namespace
{
std::vector<std::string> list(const std::string & s)
{
  std::vector<std::string> all;
  std::istringstream in(s);
  for (std::string one; std::getline(in, one, ',');)
    all.push_back(one);
  return all;
}

struct Off
{
  double most = 0, squares = 0, at = 0;
  std::size_t number = 0;
  void add(double x, double where)
  {
    if (x > most)
      most = x, at = where;
    squares += x * x, ++number;
  }
  double mean() const { return std::sqrt(squares / std::max<std::size_t>(number, 1)); }
};
} // namespace

int main(int argc, char ** argv)
{
  const std::string shape = argc > 5 ? argv[1] : "", cells = argc > 5 ? argv[2] : "";
  if ((shape != "flat" && shape != "inside" && shape != "outside") || (cells != "quad4" && cells != "quad9" && cells != "hex8"))
    {
      std::fprintf(stderr, "usage: linear_form flat|inside|outside quad4|quad9|hex8 SIZE -|FIRST E[,E...] [TOLERANCE[,TOLERANCE...]] [PETSc's options]\n");
      return 2;
    }
  const int size = std::stoi(argv[3]);
  const std::string first = argv[4];
  const auto tolerances = argc > 6 && argv[6][0] != '-' ? list(argv[6]) : std::vector<std::string>{};
  LibMeshInit init(argc, argv);
  try
    {
      const bool flat = shape == "flat", solid = cells == "hex8";
      const auto type = solid ? HEX8 : cells == "quad9" ? QUAD9 : QUAD4;
      ReplicatedMesh mesh(init.comm());
      if (flat)
        build_waved(mesh, type, solid ? size / 2 : size / 4, solid ? size : size / 4);
      else if (first == "-")
        build_uneven(mesh, type, size, solid ? size : size / 4);
      else
        build(mesh, type, {1, 2, unsigned(type == QUAD9 ? size / 2 : size), std::stod(first)}, type == QUAD4 ? 2 * size : size);
      const boundary_id_type wall = flat ? 0 : shape == "inside" ? wall_side : outer_side;
      const double R1 = shape == "outside" ? 2 : 1, R2 = 3 - R1;
      const auto up = [&](const Node & n) { return flat ? (solid ? Point(0, 0, 1) : Point(0, 1)) : Point(n.unit() * (R2 - R1)); };
      const auto radius = [&](const Node & n) { return flat ? n * up(n) : n.norm(); };
      std::printf("%s %s %d, first cell %s: %zu nodes\n", shape.c_str(), cells.c_str(), size, first.c_str(), std::size_t(mesh.n_nodes()));
      for (const auto & length : list(argv[5]))
        {
          const double e = std::stod(length);
          const Smoothing exact{flat ? 1 : solid ? 3 : 2, e, R1, R2};
          const auto solve = [&](Solver how) {
            const auto start = std::chrono::steady_clock::now();
            auto w = solve_smoothed(mesh, e, {wall}, how);
            return std::pair{w, std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count()};
          };
          const auto [w, time] = solve(Solver::direct);
          const auto from = smoothed_distance(w, gradient_by_elements(mesh, w), e);
          Off of_w, of_d;
          double least = 1, lowest = INFINITY, spans = 0;
          Point worst;
          for (const auto * cell : mesh.element_ptr_range())
            {
              double low = INFINITY, high = 0;
              for (const auto & n : cell->node_ref_range())
                low = std::min(low, exact.d(radius(n))), high = std::max(high, exact.d(radius(n)));
              spans = std::max(spans, (high - low) / e);
            }
          for (const auto * n : mesh.node_ptr_range())
            {
              const double r = radius(*n), h = std::abs(r - R1);
              if (const double off = std::abs(w[n->id()] - exact.w(r)); off > of_w.most)
                worst = *n;
              of_w.add(std::abs(w[n->id()] - exact.w(r)), h);
              least = std::min(least, w[n->id()]);
              if (w[n->id()] > 0)
                of_d.add(std::abs(from.distance[n->id()] - exact.d(r)), h);
              else
                lowest = std::min(lowest, h);
            }
          std::printf("e %-6g a cell spans %.3g; direct %6.2f s: w %8.2e, %8.2e at %.3f (%.3f %.3f %.3f); least %9.2e; lost %zu from %.3f; d %8.2e, %8.2e at %.3f\n", e, spans, time,
                      of_w.most, of_w.mean(), of_w.at, worst(0), worst(1), worst(2), least, from.lost, lowest,
                      of_d.most, of_d.mean(), of_d.at);
          std::printf("         direction, mean and most:");
          for (const bool of_distance : {false, true})
            for (const bool elements : {true, false})
              {
                if (of_distance && from.lost)
                  continue;
                const auto & f = of_distance ? from.distance : w;
                const auto g = elements ? gradient_by_elements(mesh, f) : gradient_by_least_squares(mesh, f);
                Off turned;
                for (const auto * n : mesh.node_ptr_range())
                  if (const double h = std::abs(radius(*n) - R1); h < 0.7 && w[n->id()] > 0)
                    {
                      const Point way = g[n->id()] * (of_distance ? 1. : -1.);
                      turned.add(std::atan2(way.cross(up(*n)).norm(), way * up(*n)) * 180 / pi, h);
                    }
                std::printf(" %s by %s %.3g, %.3g at %.3f;", of_distance ? "d" : "w", elements ? "elements" : "least squares", turned.mean(), turned.most, turned.at);
              }
          std::printf("\n");
          for (const auto & tolerance : tolerances)
            {
              if (PetscOptionsSetValue(nullptr, "-ksp_rtol", tolerance.c_str()))
                return 2;
              try
                {
                  const auto [other, its_time] = solve(Solver::multigrid);
                  const auto its = smoothed_distance(other, gradient_by_elements(mesh, other), e);
                  double apart = 0, off = 0;
                  for (const auto * n : mesh.node_ptr_range())
                    if (w[n->id()] > 0 && other[n->id()] > 0)
                      {
                        apart = std::max(apart, std::abs(its.distance[n->id()] - from.distance[n->id()]));
                        off = std::max(off, std::abs(its.distance[n->id()] - exact.d(radius(*n))));
                      }
                  std::printf("         multigrid %s %6.2f s: lost %zu; d %8.2e; from the direct one %8.2e, over the mesh's own error %.1e\n", tolerance.c_str(), its_time, its.lost, off, apart,
                              apart / of_d.most);
                }
              catch (const std::exception & e)
                {
                  std::printf("         multigrid %s: %s\n", tolerance.c_str(), e.what());
                }
              if (PetscOptionsClearValue(nullptr, "-ksp_rtol"))
                return 2;
            }
          std::fflush(stdout);
        }
      return 0;
    }
  catch (const std::exception & e)
    {
      std::fprintf(stderr, "linear_form: %s\n", e.what());
      return 2;
    }
}
