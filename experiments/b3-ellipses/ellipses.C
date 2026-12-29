// ellipses TURN COLUMNS [reach | directory [rounding [tilt]]]: the stacked ellipses with a corner of TURN degrees, three nested levels.
// COLUMNS: field (the field's lines, slid by at most 10 degrees), lines (not slid), straight or normals.
// A number after `normals` is the reach of their smoothing. A directory: the meshes are written there; -: nowhere. Then the
// generator's rounding of the layers over the corner, 0.5 if not given, and the largest tilt of sliding, 10 degrees.

#include "bodies.h"
#include "competitors.h"
#include "faults.h"
#include "generator.h"
#include "mesh_file.h"

#include "libmesh/libmesh.h"
#include "libmesh/replicated_mesh.h"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <string>

using namespace meshgen;

int main(int argc, char ** argv)
{
  libMesh::LibMeshInit init(argc, argv);
  if (argc < 3)
    {
      std::cerr << "usage: ellipses TURN field|lines|straight|normals [reach | directory]\n";
      return 2;
    }
  const std::string way = argv[2], more = argc > 3 ? argv[3] : "";
  const bool number = !more.empty() && more.find_first_not_of("0123456789.") == std::string::npos;
  const double reach = number ? std::stod(more) : 3;
  try
    {
      StackedEllipses body;
      body.turn = std::stod(argv[1]);
      const Outline wall = body.wall();
      const int levels = 3, finest = 1 << (levels - 1);
      Request r{wall};
      // the finest level's nodes; on the coarsest, 0.1 apart at most, 0.01 at the corner and 0.03 at the nose, growing by 1.2 at most
      r.nodes = wall_nodes(wall, 0.1 / finest, 0.01 / finest, std::pow(1.2, 1. / finest), finest, 0.03 / finest);
      r.extension = 4, r.outer.distance = 1;
      r.first = [](double) { return 1e-4; };
      r.growth = 1.15, r.layers = 72, r.levels = levels, r.named = 0;
      if (argc > 4)
        r.rounding = std::stod(argv[4]);
      const double tilt = argc > 5 ? std::stod(argv[5]) : 10;
      const auto around = outer_surface(r);
      const auto start = std::chrono::steady_clock::now();
      if (way == "field")
        r.slide = {tilt, 0.025, 1.5, 4};
      else if (way == "straight")
        r.given = straight_lines(wall, around, r.nodes);
      else if (way == "normals")
        r.given = smoothed_normals(wall, around, r.nodes, reach);
      else if (way != "lines")
        throw std::invalid_argument("no columns called '" + way + "'");
      const auto family = generate(init.comm(), r);
      const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
      const Complex end = family.levels.back().points.back();
      const std::string more_said = way == "normals" ? " over a reach of " + std::to_string(reach).substr(0, 4)
                                    : way == "field" ? " slid by up to " + std::to_string(tilt).substr(0, 4) + " degrees" : "";
      std::printf("turn %s, %s%s, rounding %.2f: made in %.1f s; the last column ends at (%.3f, %.3f)\n", argv[1], way.c_str(), more_said.c_str(), r.rounding, seconds,
                  end.real(), end.imag());
      std::printf("  level     cells   faults  least scaled Jacobian   skew   growth   turn's change, where (x, layer)   axis, degrees   wall off   first cells off   kink from 0.03 up   outer nodes: widest over narrowest, neighbours\n");
      for (int l = 0; l < levels; ++l)
        {
          const auto & g = family.levels[l];
          const auto m = measure(g);
          libMesh::ReplicatedMesh mesh(init.comm());
          g.fill(mesh, libMesh::QUAD4);
          const auto report = look_over(mesh);
          // the wall's nodes against the ellipses' own equations
          double off = 0;
          for (unsigned int i = 0; i < g.across; ++i)
            {
              const Complex w = g.at(i, 0), z = w - (w.real() <= body.corner().real() ? Complex(body.first) : body.centre());
              const double a = w.real() <= body.corner().real() ? body.first : body.second * body.height, b = w.real() <= body.corner().real() ? 1 : body.height,
                           x = z.real() / a, y = z.imag() / b;
              off = std::max(off, x > 0 ? std::abs(z.imag() - b) : std::abs(x * x + y * y - 1) / 2 / std::hypot(x / a, y / b));
            }
          // a layer's sharpest turn from 0.03 above the corner up, near the corner
          double kink = 0;
          for (unsigned int j = 1; j < g.up; ++j)
            for (unsigned int i = 1; i + 1 < g.across; ++i)
              if (std::abs(g.at(i, 0) - body.corner()) < 0.1 && std::abs(g.at(i, j) - g.at(i, 0)) > 0.03 && std::abs(g.at(i, j) - g.at(i, 0)) < 0.5)
                kink = std::max(kink, std::abs(std::arg((g.at(i + 1, j) - g.at(i, j)) / (g.at(i, j) - g.at(i - 1, j)))) * 180 / std::acos(-1.));
          double wide = 0, narrow = 1e9, beside = 1;
          for (unsigned int i = 0; i + 1 < g.across; ++i)
            {
              const double gap = std::abs(g.at(i + 1, g.up - 1) - g.at(i, g.up - 1));
              wide = std::max(wide, gap), narrow = std::min(narrow, gap);
              if (const double last = i > 0 ? std::abs(g.at(i, g.up - 1) - g.at(i - 1, g.up - 1)) : gap; true)
                beside = std::max({beside, gap / last, last / gap});
            }
          // the first cells, which are 1e-4 on level 0
          double first = 0;
          if (l == 0)
            for (unsigned int i = 0; i < g.across; ++i)
              first = std::max(first, std::abs(std::abs(g.at(i, 1) - g.at(i, 0)) / 1e-4 - 1));
          std::printf("  %5d %4ux%-4u %8zu %20.3f %8.1f %8.4f %12.2f (%.3f, %u) %20.4f %12.1e %12.1e %12.1f %20.1f %8.2f\n", l, g.across - 1, g.up - 1, report.faults.size(), m.scaled_jacobian,
                      m.skew, m.growth, m.turn_jump, g.at(m.turn_column, 0).real(), m.turn_layer, axis_angle(g, false), off, first, kink, wide / narrow, beside);
          if (!number && !more.empty())
            if (more != "-") write_mesh(mesh, more + "/ellipses" + argv[1] + "-" + way + ".L" + std::to_string(l) + ".e");
        }
      return 0;
    }
  catch (const std::exception & e)
    {
      std::cerr << "ellipses " << argv[1] << " " << way << " " << more << ": " << e.what() << "\n";
      return 2;
    }
}
