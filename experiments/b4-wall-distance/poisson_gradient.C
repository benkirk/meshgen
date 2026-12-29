// poisson_gradient quad4|quad9|hex8 "SIZES" [PETSc's options]: findings P2 and P3 on Poisson's field over a circle or a sphere of radius 1, no flux
// through the one at 2. For each mesh of a sequence, by each way of taking the gradient at the nodes:
//   P2  how far the gradient is from the exact one, over the largest there is, 1.5 for the circle and 7/3 for the sphere: the largest and the root
//       mean square over all nodes, and the largest at nodes on no boundary, on the wall and on the outer side; and the largest angle between the two, in degrees, at nodes with
//       a gradient of a hundredth of the largest or more, for it is nothing on the outer side
//   P3  how far the distance made of it is from what the formula gives from the exact field, over the gap; and how far that is from the true distance
// The ways: least squares (ls), the average over the elements (fe), and in the plane the differences along the columns (columns), which know the numbering.
//
// SIZE is the number of node spacings round a whole ring, or of cells each way on a sixth of a shell; the layers are half as many, or as many. A ring's
// columns are turned by 0.3 radians on the way out. The first cell is 10,000 times longer than tall on every mesh, and the layers grow by one law.

#include "analytic.h"
#include "field.h"
#include "recover.h"

#include "libmesh/libmesh.h"
#include "libmesh/node.h"
#include "libmesh/replicated_mesh.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <map>
#include <sstream>
#include <string>

using namespace meshgen;
using libMesh::Point;

namespace
{

const double pi = std::acos(-1.);

/// The layers' heights from 0 to 1: expm1(a j / up) / expm1(a), whose first step is `first`.
std::vector<double> heights(int up, double first)
{
  double low = 1e-6, high = 60;
  for (int k = 0; k < 200; ++k)
    {
      const double a = (low + high) / 2;
      (std::expm1(a / up) / std::expm1(a) > first ? low : high) = a;
    }
  std::vector<double> h;
  for (int j = 0; j <= up; ++j)
    h.push_back(j == up ? 1 : std::expm1(low * j / up) / std::expm1(low));
  return h;
}

struct Off
{
  double most = 0, mean = 0, inside = 0, wall = 0, outer = 0, angle = 0, distance = 0;
};

} // namespace

int main(int argc, char ** argv)
{
  const std::string what = argc > 2 ? argv[1] : "";
  if (what != "quad4" && what != "quad9" && what != "hex8")
    {
      std::fprintf(stderr, "usage: poisson_gradient quad4|quad9|hex8 \"SIZES\" [PETSc's options]\n");
      return 2;
    }
  std::istringstream sizes(argv[2]);
  libMesh::LibMeshInit init(argc, argv);
  const bool solid = what == "hex8";
  std::printf("%s\n size    nodes  way      gradient off: most      mean           inside the mesh    on the wall        outer side         angle, degrees     distance off the formula's\n", what.c_str());
  std::map<std::string, std::array<double, 7>> before;
  int size_before = 0;
  try
    {
      for (int n; sizes >> n;)
        {
          libMesh::ReplicatedMesh mesh(init.comm());
          // one law of growth for the whole sequence: the coarsest mesh's cells are 10,000 to 1, and each finer mesh's first layers divide them
          static const int coarsest = n;
          const int up = solid ? n : n / 2, up0 = solid ? coarsest : coarsest / 2;
          const double long_side = solid ? pi / 2 / coarsest : 2 * pi / coarsest;
          const auto h0 = heights(up0, long_side * 1e-4);
          const double rate = std::log((h0[2] - h0[1]) / h0[1]) * up0; // the law's a
          std::vector<double> h;
          for (int j = 0; j <= up; ++j)
            h.push_back(j == up ? 1 : std::expm1(rate * j / up) / std::expm1(rate));
          Columns columns;
          if (solid)
            {
              build_shell(mesh, {1, 2, unsigned(up)}, n);
              for (auto * node : mesh.node_ptr_range())
                static_cast<Point &>(*node) *= (1 + h[std::lround((node->norm() - 1) * up)]) / node->norm();
            }
          else
            {
              std::vector<Point> wall, outer;
              for (int i = 0; i < n; ++i)
                wall.push_back(Point(std::cos(2 * pi * i / n), -std::sin(2 * pi * i / n))), outer.push_back(wall.back() * 2);
              columns = build_columns(mesh, wall, outer, h, what == "quad9" ? libMesh::QUAD9 : libMesh::QUAD4, true);
              for (auto * node : mesh.node_ptr_range())
                {
                  const double turn = 0.3 * (node->norm() - 1), x = (*node)(0), y = (*node)(1);
                  (*node)(0) = x * std::cos(turn) - y * std::sin(turn), (*node)(1) = x * std::sin(turn) + y * std::cos(turn);
                }
            }
          const auto phi = solve_poisson(mesh);
          const auto slope = [&](double r) { return solid ? 8 / (3 * r * r) - r / 3 : 2 / r - r / 2; };
          const auto field = [&](double r) { return solid ? (1 - r * r) / 6 + 8. / 3 * (1 - 1 / r) : (1 - r * r) / 4 + 2 * std::log(r); };
          std::vector<std::pair<std::string, std::vector<libMesh::RealGradient>>> ways{{"ls", gradient_by_least_squares(mesh, phi)}, {"fe", gradient_by_elements(mesh, phi)}};
          if (!solid)
            ways.emplace_back("columns", nodal_gradient(mesh, columns, phi));
          double method = 0;
          for (const auto & [way, gradient] : ways)
            {
              const auto made = poisson_distance(phi, gradient);
              Off off;
              const double whole = slope(1);
              for (const auto * node : mesh.node_ptr_range())
                {
                  const double r = node->norm(), g = std::max(slope(r), 0.), exact = -g + std::sqrt(g * g + 2 * std::max(field(r), 0.));
                  const Point out = *node / r, found = gradient[node->id()];
                  const double miss = (found - out * g).norm() / whole;
                  off.most = std::max(off.most, miss), off.mean += miss * miss;
                  const double x = (*node)(0) * (1 - 1e-9);
                  if (r > 1 + 1e-9 && r < 2 - 1e-9 && !(solid && (std::abs((*node)(1)) > x || std::abs((*node)(2)) > x)))
                    off.inside = std::max(off.inside, miss);
                  if (r < 1 + 1e-9)
                    off.wall = std::max(off.wall, miss);
                  if (r > 2 - 1e-9)
                    off.outer = std::max(off.outer, miss);
                  if (g > 0.01 * whole)
                    off.angle = std::max(off.angle, std::atan2(found.cross(out).norm(), found * out) * 180 / pi);
                  off.distance = std::max(off.distance, std::abs(made.distance[node->id()] - exact));
                  method = std::max(method, std::abs(exact - (r - 1)));
                }
              off.mean = std::sqrt(off.mean / mesh.n_nodes());
              const std::array<double, 7> all{off.most, off.mean, off.inside, off.wall, off.outer, off.angle, off.distance};
              std::printf("%5d %8zu  %-8s", n, std::size_t(mesh.n_nodes()), way.c_str());
              for (int k = 0; k < 7; ++k)
                {
                  std::printf("  %9.3g", all[k]);
                  if (size_before)
                    std::printf(" (%5.2f)", std::log(before[way][k] / all[k]) / std::log(double(n) / size_before));
                  else
                    std::printf("        ");
                }
              std::printf("\n");
              before[way] = all;
            }
          std::printf("       the formula's own distance is off the true one by at most %.3g\n", method);
          size_before = n;
        }
      return 0;
    }
  catch (const std::exception & e)
    {
      std::fprintf(stderr, "poisson_gradient: %s\n", e.what());
      return 2;
    }
}
