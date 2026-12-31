// volumes ellipsoids|spheres N LEVELS lines|straight [PREFIX]: nested volumes around a body, what is wrong with them, and what is measured on them.
//
// The bodies are those of exact_lines.C. The finest wall has N by N quads on each of a cube's six faces, and as many layers; the first cell is 1e-4 of the shortest way between the two
// bodies, and no cell more than 1.2 times the next, both on the finest level. With PREFIX each level is written as PREFIX-L.e, 0 the coarsest. One rank.

#include "confocal.h"
#include "faults.h"
#include "grow.h"
#include "mesh_file.h"

#include "libmesh/libmesh.h"
#include "libmesh/replicated_mesh.h"

#include <sys/resource.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdio>
#include <iostream>
#include <map>
#include <string>

using namespace meshgen;
using libMesh::Point;

namespace
{

double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

/// How far a cube's 48 symmetries take a sphere's volume from itself, at most
double asymmetry(const Volume & v)
{
  const auto key = [](const Point & x) { return std::array<long, 3>{std::lround(x(0) * 1e9), std::lround(x(1) * 1e9), std::lround(x(2) * 1e9)}; };
  std::map<std::array<long, 3>, std::size_t> foot;
  for (std::size_t i = 0; i < v.columns; ++i)
    foot[key(v.at(i, 0))] = i;
  int p[3] = {0, 1, 2};
  double most = 0;
  do
    for (int signs = 0; signs < 8; ++signs)
      {
        const auto image = [&](const Point & x) {
          Point y;
          for (int k = 0; k < 3; ++k)
            y(k) = x(p[k]) * (signs >> k & 1 ? -1 : 1);
          return y;
        };
        for (std::size_t i = 0; i < v.columns; ++i)
          {
            const auto to = foot.at(key(image(v.at(i, 0))));
            for (unsigned int j = 0; j < v.up; ++j)
              most = std::max(most, (image(v.at(i, j)) - v.at(to, j)).norm());
          }
      }
  while (std::next_permutation(p, p + 3));
  return most;
}

} // namespace

int main(int argc, char ** argv)
{
  const std::vector<std::string> args(argv + 1, argv + argc);
  if (args.size() < 4 || args.size() > 5 || (args[0] != "ellipsoids" && args[0] != "spheres") || (args[3] != "lines" && args[3] != "straight"))
    {
      std::cerr << "usage: volumes ellipsoids|spheres N LEVELS lines|straight [PREFIX]\n";
      return 2;
    }
  libMesh::LibMeshInit init(1, argv);
  try
    {
      const bool round = args[0] == "spheres", lines = args[3] == "lines";
      const Confocal & exact = round ? spheres : ellipsoids;
      const unsigned int n = std::stoul(args[1]), levels = std::stoul(args[2]);
      const Ellipsoid body(exact.axes), outer(exact.around());
      GrowRequest r{cubed(body, n, levels), body, outer};
      const double gap = std::min({outer.axes(0) - body.axes(0), outer.axes(1) - body.axes(1), outer.axes(2) - body.axes(2)});
      r.first = [gap](const Point &) { return 1e-4 * gap; };
      r.growth = 1.2, r.layers = n, r.named = levels - 1;
      const double t0 = now();
      const auto g = lines ? grow(init.comm(), r) : lay(r, straight(r));
      const double t1 = now();
      double shortest = 1e300, longest = 0;
      for (const auto & c : g.columns)
        shortest = std::min(shortest, c.length()), longest = std::max(longest, c.length());
      std::printf("%s n %u, %u levels, %s: made in %.1f s; columns from %.3f to %.3f long, first cell %.2e\n", args[0].c_str(), n, levels, args[3].c_str(), t1 - t0, shortest, longest, 1e-4 * gap);

      bool sound = true, nested = true;
      for (unsigned int l = 0; l < levels; ++l)
        {
          const auto & v = g.levels[l];
          libMesh::ReplicatedMesh mesh(init.comm());
          v.fill(mesh);
          const auto report = look_over(mesh);
          sound = sound && report.faults.empty();
          if (l > 0)
            for (unsigned int j = 0; j < g.levels[l - 1].up; ++j)
              for (std::size_t i = 0; i < g.levels[l - 1].columns; ++i)
                nested = nested && g.levels[l - 1].at(i, j) == v.at(i, 2 * j);
          const auto m = measure(v);
          const auto wall = evenness(v.layer(0)), out = evenness(v.layer(v.up - 1));
          std::printf("  level %u: %u quads a face, %u layers, %zu nodes | faults %zu | off the body %.1e, off the outer surface %.1e", l, n >> (levels - 1 - l), v.up - 1, v.points.size(), report.faults.size(),
                      off_shape(v.layer(0), body) / body.size(), off_shape(v.layer(v.up - 1), outer) / body.size());
          if (round)
            std::printf(" | symmetries kept to %.1e", asymmetry(v));
          std::printf("\n           smallest scaled Jacobian %.3f, the wall's own smallest corner %.3f | growth %.3f | skew, degrees: most %.2f rms %.2f, outside most %.2f rms %.2f\n",
                      report.smallest_scaled_jacobian, look_over(v.layer(0)).smallest_corner, m.growth, m.skew, m.skew_rms, m.outer_skew, m.outer_skew_rms);
          std::printf("           areas, wall then outside: variation %.3f %.3f | most over least %.2f %.2f | neighbours %.3f %.3f\n", wall.variation, out.variation, wall.extremes, out.extremes,
                      wall.neighbours, out.neighbours);
          if (args.size() > 4)
            write_mesh(mesh, args[4] + "-" + std::to_string(l) + ".e");
        }
      rusage use;
      getrusage(RUSAGE_SELF, &use);
      std::printf("  %s; levels %s; %.1f s in all, %.2f GB\n", sound ? "no faults" : "FAULTS", nested ? "nested to the bit" : "NOT NESTED", now() - t0, use.ru_maxrss / 1048576.);
      return sound && nested ? 0 : 1;
    }
  catch (const std::exception & e)
    {
      std::cerr << "volumes: " << e.what() << "\n";
      return 2;
    }
}
