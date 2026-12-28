// A measurement, not a test: a double cone whose first column is the axis ahead of its tip, the wall graded into the tip.
// tip [DIR]: prints the table of REPORT.md; with DIR, writes each coarser mesh there as rows of points.

#include "faults.h"
#include "generator.h"

#include "libmesh/elem.h"
#include "libmesh/libmesh.h"
#include "libmesh/replicated_mesh.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <string>

using namespace meshgen;

namespace
{

const double deg = std::acos(-1.) / 180;

} // namespace

int main(int argc, char ** argv)
{
  libMesh::LibMeshInit init(argc, argv);
  const Complex a = std::polar(1., 25 * deg), b = a + std::polar(1., 55 * deg);
  const Outline wall({line(0, a), line(a, b), line(b, b + 1.)});
  std::printf("  tip spacing  cap  columns  faults  least Jacobian  cells under sin 45   beyond 0.01 of the tip   |  angle between layer and "
              "axis at 1e-3, 1e-2, 0.1, 0.8 ahead   | first gap over second at 0.8 | off square by the solver's rule, 0.1 and 0.8 ahead\n");
  for (const double tip : {0., 1e-2, 1e-3, 1e-4} /* on the finest level; 0: not graded */)
    for (const double cap : {0., 20.})
      {
        Request r{wall};
        r.nodes = wall_nodes(wall, 0.03, 3e-3, 1.15, 4, tip);
        r.extension = 2, r.outer.distance = 0.8;
        r.first = [](double) { return 1e-4; };
        r.growth = 1.15, r.layers = 64, r.levels = 2;
        if (cap > 0)
          r.slide = {cap, 0.025, 1.5, 4};
        const auto g = generate(init.comm(), r).levels[0];
        libMesh::ReplicatedMesh mesh(init.comm());
        g.fill(mesh, libMesh::QUAD4);
        const auto report = look_over(mesh);
        int low = 0, far = 0;
        for (const auto * e : mesh.element_ptr_range())
          if (scaled_jacobian(*e) < std::sin(45 * deg))
            ++low, far += e->vertex_average().norm() > 0.01;
        std::printf("  %8.0e %6.0f %7u %7zu %12.3f %14d %22d            |", std::abs(g.at(1, 0)), cap, g.across, report.faults.size(),
                    report.smallest_scaled_jacobian, low, far);
        const auto layer = [&](double ahead) {
          unsigned int j = 1;
          while (j + 1 < g.up && std::abs(g.at(0, j)) < ahead * (1 - 1e-9))
            ++j;
          return j;
        };
        for (const double ahead : {1e-3, 1e-2, 0.1, 0.8})
          std::printf(" %6.1f", std::arg(g.at(1, layer(ahead)) - g.at(0, layer(ahead))) / deg);
        const auto t = g.up - 1;
        std::printf("   | %6.2f |", std::abs(g.at(1, t) - g.at(0, t)) / std::abs(g.at(2, t) - g.at(1, t)));
        for (const double ahead : {0.1, 0.8})
          {
            Grid one; // the one layer, to ask the axis rule of it
            one.across = g.across, one.up = 1;
            for (unsigned int i = 0; i < g.across; ++i)
              one.points.push_back(g.at(i, layer(ahead)));
            std::printf(" %7.2f", axis_angle(one, false));
          }
        std::printf("\n");
        if (argc > 1)
          {
            char name[200];
            std::snprintf(name, sizeof name, "%s/tip_%.0e_%.0f.txt", argv[1], tip, cap);
            std::ofstream f(name);
            f.precision(12), f << g.across << " " << g.up << "\n";
            for (const auto z : g.points)
              f << z.real() << " " << z.imag() << "\n";
          }
      }
  return 0;
}
