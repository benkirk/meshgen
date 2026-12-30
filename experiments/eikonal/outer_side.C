// outer_side SHAPE quad4|quad9|hex8 SIZE E[,E...] [PETSc's options]: what to ask of the outer side for the linear form of the smoothed eikonal, four ways, one length e after another on one mesh
// (step E2 of docs/SPRINT-eikonal.md).
//
// SHAPE  ring:R, shell:R (hex8)   the outer side at radius R round a wall of radius 1; shell:RxN: with N cells each way along the wall and not 12
//        flat:T                   over a flat wall of length 2, the outer side tilted by T degrees, from a height of 1 up
//        ellipse                  a quarter of an ellipse of half axes 2 and 1 in a circle of radius 3
//        corner:even, corner:tilted   a compression corner of 30 degrees between walls of length 2; the outer side is square to the bisector, or parallel to the second wall and so tilted by 30 degrees
//                                 to the first
//        lean:T                   a flat wall whose ends lean over to the right by T degrees, with d = y asked for everywhere: the right end's slope is -sin T
// SIZE   node spacings from the wall to the outer side, all alike. Along the wall: 64 on a ring, 12 cells each way on a shell, and elsewhere about as long as those.
//
// The ways: no flux; the exact distance given; dd/dn = 1; the exact slope given, on every side that is not wall. The others have no flux through the ends.
//
// What each is held against is d with nothing beyond: the same mesh goes on for as far again, cell for cell, and ends in the exact slope. So the mesh's own error is in both, and what is left is
// what the outer side does. For lean it is y itself. By nodes of the outer side: the slope of d along the side's normal, least and most; d less the reference, in lengths e; degrees between the two
// directions, and between d's and the exact one: root mean square, then the largest. Depth: how far from the outer side, in lengths e, a direction is still over 1 degree off the reference's. All directions are by elements, from d.
// Cholesky: whether CHOLMOD, which stops at a matrix that is not positive definite, solves it. Multigrid: its d less the direct solve's, at most, in lengths e.

#include "analytic.h"
#include "exact.h"
#include "field.h"
#include "recover.h"
#include "shapes.h"
#include "wall_distance.h"

#include "libmesh/boundary_info.h"
#include "libmesh/elem.h"
#include "libmesh/petsc_macro.h"

#include <petscsys.h>

#include <array>
#include <chrono>
#include <cstdio>
#include <limits>
#include <map>
#include <sstream>
#include <string>

using namespace libMesh;
using namespace meshgen;

namespace
{
struct Off
{
  double most = 0, squares = 0;
  std::size_t number = 0;
  void add(double x) { most = std::max(most, std::abs(x)), squares += x * x, ++number; }
  double mean() const { return std::sqrt(squares / std::max<std::size_t>(number, 1)); }
};

double degrees_between(const Point & a, const Point & b) { return std::atan2(a.cross(b).norm(), a * b) * 180 / pi; }

/// A solve by CHOLMOD's Cholesky, or nothing if the matrix is not positive definite.
template <class Solve>
bool by_cholesky(const Solve & solve)
{
  const std::pair<const char *, const char *> asked[] = {{"-pc_type", "cholesky"}, {"-pc_factor_mat_solver_type", "cholmod"}};
  for (const auto & [name, value] : asked)
    if (PetscOptionsSetValue(nullptr, name, value))
      throw std::runtime_error("PETSc does not take its options");
  bool solved = true;
  try
    {
      solve();
    }
  catch (const std::exception &)
    {
      solved = false;
    }
  for (const auto & [name, value] : asked)
    if (PetscOptionsClearValue(nullptr, name))
      throw std::runtime_error("PETSc does not take its options");
  return solved;
}
} // namespace

int main(int argc, char ** argv)
{
  const std::string what = argc > 4 ? argv[1] : "", cells = argc > 4 ? argv[2] : "", kind = what.substr(0, what.find(':')), rest = what.size() > kind.size() ? what.substr(kind.size() + 1) : "";
  const bool solid = cells == "hex8", lean = kind == "lean";
  if ((cells != "quad4" && cells != "quad9" && !solid) || solid != (kind == "shell") ||
      !(kind == "ellipse" || (kind == "corner" && (rest == "even" || rest == "tilted")) || ((kind == "ring" || kind == "shell" || kind == "flat" || lean) && !rest.empty())))
    {
      std::fprintf(stderr, "usage: outer_side ring:R|flat:T|ellipse|corner:even|corner:tilted|lean:T quad4|quad9 SIZE E[,E...] [PETSc's options]\n       outer_side shell:R hex8 SIZE E[,E...]\n");
      return 2;
    }
  const int up = std::stoi(argv[3]);
  LibMeshInit init(argc, argv);
  try
    {
      const auto type = solid ? HEX8 : cells == "quad9" ? QUAD9 : QUAD4;
      // the mesh, and the one that goes on for as far again: the first one's nodes are the second one's first
      ReplicatedMesh mesh(init.comm()), longer(init.comm());
      std::vector<Point> wall, outer;
      int corner_column = -1;
      if (solid)
        {
          const double R = std::stod(rest);
          const unsigned int around = rest.find('x') == std::string::npos ? 12 : std::stoi(rest.substr(rest.find('x') + 1));
          build_shell(mesh, {1, R, unsigned(up)}, around);
          build_shell(longer, {1, 2 * R - 1, 2 * unsigned(up)}, around);
        }
      else
        {
          const auto line = [&](Point a, Point b, Point c, Point d, int n) { // wall from a to b, outer side from c to d
            for (int i = wall.empty() ? 0 : 1; i <= n; ++i)
              wall.push_back(a + (b - a) * (double(i) / n)), outer.push_back(c + (d - c) * (double(i) / n));
          };
          if (kind == "ring")
            for (int i = 0; i <= 64; ++i)
              wall.push_back(space(std::polar(1., pi / 2 * (1 - i / 64.)))), outer.push_back(wall.back() * std::stod(rest));
          else if (kind == "ellipse")
            for (int i = 0; i <= 3 * up; ++i)
              {
                const Complex at = std::polar(1., pi / 2 * (1 - i / (3. * up)));
                wall.emplace_back(2 * at.real(), at.imag()), outer.push_back(space(3. * at));
              }
          else if (kind == "flat")
            line({0, 0}, {2, 0}, {0, 1}, {2, 1 + 2 * std::tan(std::stod(rest) * pi / 180)}, 2 * up);
          else if (lean)
            line({0, 0}, {1, 0}, {std::tan(std::stod(rest) * pi / 180), 1}, {1 + std::tan(std::stod(rest) * pi / 180), 1}, up);
          else
            {
              // the outer side is the line through `from` along `along`; the end columns are square to their walls and the corner's is on the bisector
              const double c = std::cos(pi / 6);
              const Complex end(2 * c, 1), bisector = std::polar(1., 105 * pi / 180);
              const Complex along = std::polar(1., (rest == "even" ? 15 : 30) * pi / 180), from = rest == "even" ? bisector : Complex(-2, 0.5);
              const auto meets = [&](Complex foot, Complex way) { return space(foot + way * (std::conj(from - foot) * along).imag() / (std::conj(way) * along).imag()); };
              line({-2, 0}, {0, 0}, meets(-2, {0, 1}), meets(0, bisector), 2 * up);
              corner_column = wall.size() - 1;
              line({0, 0}, space(end), meets(0, bisector), meets(end, std::polar(1., 120 * pi / 180)), 2 * up);
            }
          auto far = outer;
          for (std::size_t i = 0; i < far.size(); ++i)
            far[i] = outer[i] * 2 - wall[i];
          build_columns(mesh, wall, outer, fractions(up, 0), type);
          build_columns(longer, wall, far, fractions(2 * up, 0), type);
        }
      const std::size_t nodes = mesh.max_node_id();
      for (std::size_t n = 0; n < nodes; ++n)
        if (!((mesh.point(n) - longer.point(n)).norm() < 1e-12))
          throw std::runtime_error("the longer mesh does not begin with the mesh");

      const std::vector<boundary_id_type> others = solid ? std::vector<boundary_id_type>{2, 3, 4, 5, 6} : std::vector<boundary_id_type>{2, 3, 4};
      auto exact = wall_distance(mesh, {wall_side}), far_exact = wall_distance(longer, {wall_side});
      if (lean)
        for (std::size_t n = 0; n < nodes; ++n)
          exact.distance[n] = mesh.point(n)(1), exact.direction[n] = Point(0, 1);
      const auto to_outer = wall_distance(mesh, {outer_side}).distance;
      std::map<dof_id_type, Point> normal; // at the nodes of the outer side
      for (const auto & [cell, side, set] : mesh.get_boundary_info().build_side_list())
        if (set == outer_side)
          for (const auto n : mesh.elem_ref(cell).nodes_on_side(side))
            normal[mesh.elem_ref(cell).node_id(n)] += mesh.elem_ref(cell).side_vertex_average_normal(side);
      Off tilt;
      for (auto & [n, at] : normal)
        at /= at.norm(), tilt.add(degrees_between(at, exact.direction[n]));
      const auto on_outer = coming_in(mesh, {outer_side}, exact.direction), on_ends = coming_in(mesh, {others.begin() + 1, others.end()}, exact.direction);
      double off_wall = 1; // the least slope at the ends' nodes that are not on the wall, where the direction is the average of the normals of the piece's own sides
      for (const auto & [cell, side, set] : mesh.get_boundary_info().build_side_list())
        if (set != outer_side && set != wall_side)
          for (const auto n : mesh.elem_ref(cell).nodes_on_side(side))
            if (const auto id = mesh.elem_ref(cell).node_id(n); exact.distance[id] > 0)
              off_wall = std::min(off_wall, mesh.elem_ref(cell).side_vertex_average_normal(side) * exact.direction[id]);
      std::printf("%s %s %d: %zu nodes, %zu on the outer side, tilted to the exact direction by %.1f degrees at most. The exact slope is negative on %zu of %zu outer sides, %.3f at least; on %zu of %zu at the ends, %.1e at least, and %.1e at nodes off the wall\n",
                  what.c_str(), cells.c_str(), up, nodes, normal.size(), tilt.most, on_outer.inward, on_outer.sides, on_outer.least, on_ends.inward, on_ends.sides, on_ends.least, off_wall);

      std::map<std::array<Real, 3>, Real> distance_at; // solve_laplace asks for a side's value at the nodes' own points
      for (const auto & at : normal)
        distance_at[{mesh.point(at.first)(0), mesh.point(at.first)(1), mesh.point(at.first)(2)}] = exact.distance[at.first];

      std::istringstream lengths(argv[4]);
      for (std::string length; std::getline(lengths, length, ',');)
        {
          const double e = std::stod(length);
          const auto made_of = [&](const std::vector<Real> & w) {
            const auto from = smoothed_distance(w, std::vector<RealGradient>(w.size()), e);
            if (from.lost)
              throw std::runtime_error("w is lost at " + std::to_string(from.lost) + " nodes");
            return from.distance;
          };
          std::vector<Real> reference = exact.distance;
          if (!lean)
            {
              reference = made_of(solve_smoothed(longer, e, {wall_side}, Solver::direct, others, far_exact.direction));
              reference.resize(nodes);
            }
          const auto right = gradient_by_elements(mesh, reference);
          const auto report = [&](const char * name, const std::vector<Real> & d, const std::string & more) {
            const auto g = gradient_by_elements(mesh, d);
            Off apart, turned, from_exact;
            double least = INFINITY, most = -INFINITY, depth = 0;
            for (const auto & [n, at] : normal)
              {
                least = std::min(least, g[n] * at), most = std::max(most, g[n] * at);
                apart.add((d[n] - reference[n]) / e), turned.add(degrees_between(g[n], right[n])), from_exact.add(degrees_between(g[n], exact.direction[n]));
              }
            for (std::size_t n = 0; n < nodes; ++n)
              if (exact.distance[n] > 0 && degrees_between(g[n], right[n]) > 1)
                depth = std::max(depth, to_outer[n] / e);
            std::printf("  e %-5g %-14s slope %+.3f to %+.3f; d off %.4f, %.4f e; turned %6.2f, %6.2f; from the exact one %6.2f, %6.2f; depth %4.1f e%s\n", e, name, least, most, apart.mean(), apart.most, turned.mean(), turned.most,
                        from_exact.mean(), from_exact.most, depth, more.c_str());
          };
          report("nothing beyond", reference, "");
          const std::map<std::string, std::function<std::vector<Real>(Solver)>> ways{
              {"1 no flux", [&](Solver how) { return solve_smoothed(mesh, e, {wall_side}, how); }},
              {"2 distance", [&](Solver how) {
                 const SideValue one = [](const Point &) { return 1; }, given = [&](const Point & p) { return std::exp(-distance_at.at({p(0), p(1), p(2)}) / e); };
                 return solve_laplace(mesh, {{wall_side, one}, {outer_side, given}}, {}, how, 1 / (e * e));
               }},
              {"3 dd/dn = 1", [&](Solver how) { return solve_smoothed(mesh, e, {wall_side}, how, {outer_side}); }},
              {"4 slope", [&](Solver how) { return solve_smoothed(mesh, e, {wall_side}, how, others, exact.direction); }}};
          for (const auto & [name, solve] : ways)
            {
              const bool definite = by_cholesky([&] { solve(Solver::direct); });
              std::vector<Real> d, other;
              try
                {
                  d = made_of(solve(Solver::direct)), other = made_of(solve(Solver::multigrid));
                }
              catch (const std::exception & lost)
                {
                  std::printf("  e %-5g %-14s %s; Cholesky %s\n", e, name.c_str(), lost.what(), definite ? "yes" : "NO");
                  continue;
                }
              double apart = 0;
              for (std::size_t n = 0; n < nodes; ++n)
                apart = std::max(apart, std::abs(d[n] - other[n]) / e);
              char more[100];
              std::snprintf(more, sizeof(more), "; Cholesky %s; multigrid %.0e", definite ? "yes" : "NO", apart);
              report(name.c_str(), d, more);
            }
          if (lean) // what Cholesky says of a slope far too negative, so that its "yes" means something
            std::printf("  e %-5g four times the slope: Cholesky %s\n", e, by_cholesky([&] {
                          auto way = exact.direction;
                          for (auto & at : way)
                            at *= 4;
                          solve_smoothed(mesh, e, {wall_side}, Solver::direct, others, way);
                        }) ? "yes" : "NO");
          if (corner_column >= 0)
            {
              std::printf("  e %-5g on the bisector, nothing beyond: ", e);
              for (const double r : {1., 3., 10.})
                {
                  std::size_t best = corner_column;
                  for (std::size_t n = corner_column; n < nodes; n += wall.size())
                    if (std::abs(mesh.point(n).norm() - r * e) < std::abs(mesh.point(best).norm() - r * e))
                      best = n;
                  std::printf(" at %.3g e short by %.2f%%;", mesh.point(best).norm() / e, 100 * (1 - reference[best] / exact.distance[best]));
                }
              std::printf("\n");
            }
          std::fflush(stdout);
        }
      return 0;
    }
  catch (const std::exception & e)
    {
      std::fprintf(stderr, "outer_side: %s\n", e.what());
      return 2;
    }
}
