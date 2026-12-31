// exact_lines ellipsoids|spheres N [STEPS [FIRST]]: the field's direction and lines in the shell around a body, against the exact ones.
//
// The body is a cube's six faces of N by N quads laid on the inner of two confocal ellipsoids (semi-axes 2, 1, 0.7 and 2.74, 2.12, 2) or spheres (radii 1 and 2); the shell has N layers,
// the first FIRST of each column's length (1e-4). STEPS of the march from layer to layer: 4. One rank. What it prints is told in REPORT.md.

#include "confocal.h"
#include "march.h"

#include "libmesh/libmesh.h"

#include <sys/resource.h>

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <iostream>
#include <string>

using namespace meshgen;
using libMesh::Point;

namespace
{

double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

struct Off
{
  double most = 0, sum = 0;
  std::size_t n = 0, at = 0;
  void add(double x, std::size_t where = 0)
  {
    if (x > most)
      most = x, at = where;
    sum += x * x, ++n;
  }
  double rms() const { return n ? std::sqrt(sum / n) : 0; }
};

/// How many quads a node of the cube is from its nearest seam
int from_seam(const Point & direction, int n)
{
  double c[3] = {std::abs(direction(0)), std::abs(direction(1)), std::abs(direction(2))};
  std::sort(c, c + 3);
  return std::lround(n / 2. * (1 - std::atan(c[1] / c[2]) / std::atan(1.)));
}

} // namespace

int main(int argc, char ** argv)
{
  const std::vector<std::string> args(argv + 1, argv + argc);
  if (args.size() < 2 || args.size() > 4 || (args[0] != "ellipsoids" && args[0] != "spheres"))
    {
      std::cerr << "usage: exact_lines ellipsoids|spheres N [STEPS [FIRST]]\n";
      return 2;
    }
  libMesh::LibMeshInit init(1, argv);
  try
    {
      const Confocal & exact = args[0] == "spheres" ? spheres : ellipsoids;
      const unsigned int n = std::stoul(args[1]), steps = args.size() > 2 ? std::stoul(args[2]) : 4;
      const double first = args.size() > 3 ? std::stod(args[3]) : 1e-4;
      const Ellipsoid body(exact.axes), outer(exact.around());
      const double t0 = now();
      const ShellField field(init.comm(), cubed(body, n)[0], body, outer, {n, first});
      const double t1 = now();
      const auto m = march(field, {steps});
      const double t2 = now();
      const auto & shell = field.shell;

      std::vector<int> seam(shell.columns);
      for (std::size_t i = 0; i < shell.columns; ++i)
        {
          const Point & X = shell.at(i, 0);
          seam[i] = from_seam(Point(X(0) / exact.axes(0), X(1) / exact.axes(1), X(2) / exact.axes(2)), n);
        }
      double spacing = 0, turned = 0;
      for (const auto & q : shell.quads)
        spacing += (exact.line(shell.at(q[0], 0), exact.t) - exact.line(shell.at(q[1], 0), exact.t)).norm() / shell.quads.size();
      for (std::size_t i = 0; i < shell.columns; ++i)
        turned = std::max(turned, (shell.at(i, shell.up - 1) - exact.line(shell.at(i, 0), exact.t)).norm());

      constexpr int bands = 5; // on a seam, one quad from it, 2 or 3, 4 or more; and all
      const auto band = [&](int s) { return s < 2 ? s : s < 4 ? 2 : 3; };
      Off way[bands], end[bands];
      for (unsigned int j = 1; j + 1 < shell.up; ++j)
        for (std::size_t i = 0; i < shell.columns; ++i)
          for (const int b : {band(seam[i]), 4})
            way[b].add(degrees_between(field.direction[shell.node(i, j)], exact.way(shell.at(i, j))));
      for (std::size_t i = 0; i < shell.columns; ++i)
        for (const int b : {band(seam[i]), 4})
          end[b].add((m.columns[i].points.back() - exact.line(shell.at(i, 0), exact.t)).norm(), i);
      rusage use;
      getrusage(RUSAGE_SELF, &use);
      std::printf("%s n %u steps %u first %.0e | nodes %zu | direction, degrees: rms %.5f most %.4f | line's end: rms %.4e most %.4e, in spacings %.4f | straight columns' ends off %.3f | crossings %zu\n",
                  args[0].c_str(), n, steps, first, shell.points.size(), way[4].rms(), way[4].most, end[4].rms(), end[4].most, end[4].most / spacing, turned, m.crossings);
      const char * names[4] = {"on a seam", "one quad off", "2 or 3", "4 or more"};
      for (int b = 0; b < 4; ++b)
        std::printf("    %-12s %6zu lines | direction rms %.5f most %.4f | end rms %.4e most %.4e\n", names[b], end[b].n, way[b].rms(), way[b].most, end[b].rms(), end[b].most);
      const Point X = shell.at(end[4].at, 0);
      std::printf("    the worst line starts at (%.3f, %.3f, %.3f) | the gradient itself is off the normal by %.3f degrees on the wall, %.3f outside | shell and field %.1f s, march %.1f s, %.2f GB\n", X(0), X(1),
                  X(2), field.recovered_off_wall, field.recovered_off_outer, t1 - t0, t2 - t1, use.ru_maxrss / 1048576.);
      return 0;
    }
  catch (const std::exception & e)
    {
      std::cerr << "exact_lines: " << e.what() << "\n";
      return 2;
    }
}
