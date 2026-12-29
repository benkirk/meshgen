// heg DIRECTORY [arm]: three nested meshes of the HEG cylinder, heg.L0.exo to heg.L2.exo, and what is measured on them.
// arm: table (the first cells' curve through its stations as they are) or relaxed (100 layers, cells at the shock that grow to
// twice the size by 90 degrees); neither writes a mesh.

#include "faults.h"
#include "generator.h"
#include "mesh_file.h"

#include "libmesh/libmesh.h"
#include "libmesh/replicated_mesh.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <string>

using namespace meshgen;

namespace
{

const double pi = std::acos(-1.), deg = pi / 180, R = 0.045;

/// x = y^2 / (2 radius) - nose, the origin at the cylinder's centre
struct Parabola
{
  double nose, radius;
  double inside(Complex z) const { return z.real() + nose - z.imag() * z.imag() / (2 * radius); }
  Outline drawn(double top) const
  {
    std::vector<Complex> z;
    for (int k = -400; k <= 400; ++k)
      {
        const double y = top * k / 400;
        z.push_back({y * y / (2 * radius) - nose, y});
      }
    return Outline({curve(z)});
  }
};

// Fits to the published shocks of conditions I and III, to 0.13 and 0.06 mm rms; between them; and III's, scaled about the centre
const Parabola one{.055244, .071210}, three{.056296, .076839}, middle{R + .01075, .0740},
    far{R + .016, three.radius * (R + .016) / three.nose};

} // namespace

int main(int argc, char ** argv)
{
  libMesh::LibMeshInit init(argc, argv);
  const std::string where = argc > 1 ? argv[1] : "", arm = argc > 2 ? argv[2] : "";
  if (where.empty() || (arm != "" && arm != "table" && arm != "relaxed"))
    {
      std::cerr << "usage: heg DIRECTORY [table|relaxed]\n";
      return 2;
    }
  const double flat = R / 2, half = pi * R, nose = flat + half / 2;
  const Outline wall({line({flat, -R}, {0, -R}), arc(0, {0, -R}, -pi), line({0, R}, {flat, R})});
  Request r{wall};
  const int round = 320, back = 52; // the finest level's cells, round the half circle and on each flat
  for (int k = 0; k < back; ++k)
    r.nodes.push_back(flat * k / back);
  for (int k = 0; k < round; ++k)
    r.nodes.push_back(flat + half * k / round);
  for (int k = 0; k <= back; ++k)
    r.nodes.push_back(k == back ? wall.length() : flat + half + flat * k / back);
  r.extension = 5 * R;
  r.outer.curve = close_body(far.drawn(.150), 4 * R);

  // the first cell on L2 for a cell Reynolds number of 1 at the wall of condition III: degrees from the nose, metres
  std::vector<double> places{0, 15, 30, 45, 60, 75, 88};
  const std::vector<double> cells{.068e-6, .074e-6, .092e-6, .135e-6, .230e-6, .456e-6, .935e-6};
  for (auto & p : places)
    p *= deg * R;
  const auto table = stations(places, cells);
  const AlongWall both = [&](double s) { return table(std::abs(s - nose)); };
  r.first = arm == "table" ? both : eased(both, 15 * deg * R);

  const unsigned int layers = arm == "relaxed" ? 100 : 120; // on L0, as are the growth and the size at the shock here
  r.levels = 3, r.named = 2, r.layers = 4 * layers, r.growth = std::pow(1.15, .25);
  r.shock = ToShock{middle.drawn(.200), 200e-6 / 4, 45};
  if (arm == "relaxed")
    r.shock->times = [&](double s) {
      const double t = std::clamp((std::abs(s - nose) / (deg * R) - 45) / 45, 0., 1.); // from 45 degrees to 90
      return 1 + t * t * (3 - 2 * t);
    };
  try
    {
      const auto family = generate(init.comm(), r);
      std::printf("first cell over the table's at its stations:");
      for (std::size_t k = 0; k < places.size(); ++k)
        std::printf(" %.3f", r.first(nose + places[k]) / cells[k]);
      std::printf("\n");
      for (int l = 0; l < 3; ++l)
        {
          const auto & g = family.levels[l];
          const auto m = measure(g);
          const unsigned int mid = g.across / 2;
          libMesh::ReplicatedMesh mesh(init.comm());
          g.fill(mesh, libMesh::QUAD4, {1, 3, 4, 2}); // the solver's: wall, inflow, lower exit, upper exit
          const auto report = look_over(mesh);
          std::printf("\nL%d: %u x %u cells, %zu nodes, %zu faults; least scaled Jacobian %.3f, growth %.4f, first cells' ratio %.4f, skew %.1f degrees\n",
                      l, g.across - 1, g.up - 1, g.points.size(), report.faults.size(), m.scaled_jacobian, m.growth, m.first_cells, m.skew);
          // the turn's change from node to node, ahead of 80 degrees
          const auto turn = [&](unsigned int i, unsigned int j) {
            return std::arg((g.at(i + 1, j) - g.at(i, j)) / (g.at(i, j) - g.at(i - 1, j))) / deg;
          };
          double ahead = 0;
          for (unsigned int j = 0; j < g.up; ++j)
            for (unsigned int i = 1; i + 2 < g.across; ++i)
              if (std::max(g.at(i, 0).real(), g.at(i + 1, 0).real()) < -R * std::cos(80 * deg))
                ahead = std::max(ahead, std::abs(turn(i + 1, j) - turn(i, j)));
          Grid upper;
          upper.across = g.across - mid, upper.up = g.up;
          for (unsigned int j = 0; j < g.up; ++j)
            for (unsigned int i = mid; i < g.across; ++i)
              upper.points.push_back(i == mid ? Complex(g.at(i, j).real()) : g.at(i, j));
          std::printf("  a layer's turn changes from node to node by up to %.2f degrees, at wall x %.1f mm, layer %u; within 80 degrees of the nose %.2f\n",
                      m.turn_jump, g.at(m.turn_column, 0).real() * 1e3, m.turn_layer, ahead);
          std::printf("  layers off square at the nose: %.4f degrees\n", axis_angle(upper, false));
          std::printf("  wall x mm   first cell um   column mm   shock I at mm   its cell um   shock III at mm   its cell um\n");
          for (unsigned int i = mid; i < g.across; i += 5u << l)
            {
              double at[2] = {}, cell[2] = {}, s = 0;
              for (unsigned int j = 1; j < g.up; ++j)
                {
                  const double d = std::abs(g.at(i, j) - g.at(i, j - 1));
                  for (const int k : {0, 1})
                    {
                      const double a = (k ? three : one).inside(g.at(i, j - 1)), b = (k ? three : one).inside(g.at(i, j));
                      if (a >= 0 && b < 0)
                        at[k] = s + d * a / (a - b), cell[k] = d;
                    }
                  s += d;
                }
              std::printf("  %9.2f %15.4f %11.2f %15.2f %13.1f %17.2f %13.1f\n", g.at(i, 0).real() * 1e3, std::abs(g.at(i, 1) - g.at(i, 0)) * 1e6,
                          s * 1e3, at[0] * 1e3, cell[0] * 1e6, at[1] * 1e3, cell[1] * 1e6);
            }
          if (!report.faults.empty())
            throw std::runtime_error("the mesh has faults and is not written");
          if (arm.empty())
            write_mesh(mesh, where + "/heg.L" + std::to_string(l) + ".exo");
        }
      const auto & exit = family.lines.back();
      std::printf("\nthe upper exit's lean upstream from the wall's normal, by height above the wall (mm: degrees):");
      for (int k = 0; k <= 10; ++k)
        {
          const double s = family.lengths.back() * k / 10;
          std::printf(" %.1f: %.1f", (exit.at(s).imag() - R) * 1e3, std::atan2(-exit.way(s).real(), exit.way(s).imag()) / deg);
        }
      std::printf("\n");
      return 0;
    }
  catch (const std::exception & e)
    {
      std::cerr << "heg: " << e.what() << "\n";
      return 2;
    }
}
