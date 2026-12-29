// The stacked ellipses, and the two other ways to run columns that the field's lines are set beside.

#include "check.h"
#include "competitors.h"
#include "faults.h"
#include "generator.h"
#include "bodies.h"

#include "libmesh/replicated_mesh.h"

#include <cmath>
#include <cstdio>

using namespace libMesh;
using namespace meshgen;

namespace
{

const double turn = std::acos(-1.), deg = turn / 180;

/// The wall on the ellipses' own equations; its corner, its slopes there, and the second one's centre as the plan has them
void shape(const Parallel::Communicator &)
{
  for (const double corner : {30., 40.})
    for (const double ratio : {2., 4.})
      {
        StackedEllipses e;
        e.turn = corner, e.first = ratio;
        const auto wall = e.wall();
        const auto joints = wall.corners();
        CHECK(wall.kind() == Outline::Kind::open && joints.size() == 1);
        const double at = joints.at(0).at;
        double off = 0;
        const double top = wall.nearest(e.centre() + Complex(0, 1));
        for (int k = 0; k <= 5000; ++k)
          {
            const double s = top * k / 5000;
            const Complex z = wall.at(s) - (s < at ? Complex(e.first) : e.centre());
            const double a = s < at ? e.first : e.second, x = z.real() / a, y = z.imag();
            // the equation's value over its gradient is the distance
            off = std::max(off, std::abs(x * x + y * y - 1) / 2 / std::hypot(x / a, y));
          }
        const double before = std::arg(wall.along(at, Side::before)) / deg, after = std::arg(wall.along(at, Side::after)) / deg;
        std::printf("  first %.0f:1, turn %.0f: off the ellipses by %.1e; the wall slopes %.8f, then %.8f degrees\n", ratio, corner, off, before, after);
        CHECK(off < 1e-10 && std::abs(before - 15) < 1e-6 && std::abs(after - 15 - corner) < 1e-6);
        CHECK(std::abs(wall.at(0)) < 1e-15 && std::abs(wall.at(wall.length()) - e.centre() - Complex(0.5, 1)) < 1e-12);
      }
  const StackedEllipses e;
  CHECK(std::abs(e.corner() - Complex(1.055, 0.881)) < 1e-3 && std::abs(e.centre() - Complex(2.844, 0.434)) < 1e-3);
  CHECK(refuses([] { StackedEllipses bad; bad.turn = 80; bad.wall(); }, "vertical"));
}

/// About a circle both ways give its radii
void radii(const Parallel::Communicator & comm)
{
  const Outline wall({arc(0, -1, -turn / 2)}), around({arc(0, -1.7, -turn)});
  std::vector<double> nodes;
  for (int k = 0; k <= 96; ++k)
    {
      const double u = k / 96.;
      nodes.push_back(k == 96 ? wall.length() : wall.length() * (u + 0.1 * std::sin(2 * turn * u)));
    }
  Request r{wall};
  r.nodes = nodes, r.extension = 1, r.outer.curve = around;
  r.first = [](double) { return 1e-3; };
  r.layers = 56, r.levels = 2;
  for (const bool straight : {true, false})
    {
      r.given = straight ? straight_lines(wall, around, nodes) : smoothed_normals(wall, around, nodes, 0.5);
      const auto family = generate(comm, r);
      double off = 0;
      const auto & g = family.levels.back();
      for (unsigned int i = 0; i < g.across; ++i)
        for (unsigned int j = 0; j < g.up; ++j)
          off = std::max(off, std::abs(std::arg(g.at(i, j) / wall.at(nodes[i]))));
      std::printf("  %s: off the radii by %.1e\n", straight ? "straight lines" : "smoothed normals", off);
      CHECK(off < (straight ? 1e-12 : 1e-3));
      r.given.pop_back();
      CHECK(refuses([&] { generate(comm, r); }, "one for each node"));
    }
}

/// On the stacked ellipses all three have the same wall nodes, first cells, layers and outer surface, and no faults
void alike(const Parallel::Communicator & comm)
{
  const auto wall = StackedEllipses().wall();
  Request r{wall};
  r.nodes = wall_nodes(wall, 0.05, 5e-3, 1.1, 4);
  r.extension = 4, r.outer.distance = 1;
  r.first = [](double) { return 1e-4; };
  r.growth = 1.15, r.layers = 72, r.levels = 2;
  const auto around = outer_surface(r);
  const auto field = generate(comm, r);
  r.given = straight_lines(wall, around, r.nodes);
  const auto straight = generate(comm, r);
  r.given = smoothed_normals(wall, around, r.nodes, 3);
  const auto normals = generate(comm, r);
  const auto & f = field.levels.back();
  double first = 0;
  for (const auto * mesh : {&field, &straight, &normals}) // held on the level named, the coarsest
    for (unsigned int i = 0; i < mesh->levels[0].across; ++i)
      first = std::max(first, std::abs(std::abs(mesh->levels[0].at(i, 1) - mesh->levels[0].at(i, 0)) / 1e-4 - 1));
  for (const auto * other : {&straight, &normals})
    for (std::size_t l = 0; l < 2; ++l)
      {
        const auto & g = other->levels[l];
        ReplicatedMesh mesh(comm);
        g.fill(mesh, QUAD4);
        const auto report = look_over(mesh);
        CHECK(report.faults.empty());
        const auto m = measure(g);
        std::printf("  %s, level %zu: least scaled Jacobian %.3f, skew %.1f degrees, axis %.3f\n", other == &straight ? "straight lines" : "smoothed normals", l,
                    m.scaled_jacobian, m.skew, axis_angle(g, false));
        CHECK(g.across == field.levels[l].across && g.up == field.levels[l].up);
      }
  double wall_off = 0, outer = 0;
  for (const auto * other : {&straight, &normals})
    {
      const auto & g = other->levels.back();
      for (unsigned int i = 0; i < g.across; ++i)
        {
          wall_off = std::max(wall_off, std::abs(g.at(i, 0) - f.at(i, 0)));
          const Complex end = g.at(i, g.up - 1);
          outer = std::max(outer, std::abs(around.at(around.nearest(end)) - end));
        }
      const Complex end = g.at(g.across - 1, g.up - 1), start = g.at(0, g.up - 1);
      CHECK(std::abs(start - Complex(-1)) < 1e-12);
      if (other == &straight)
        CHECK(std::abs(end - wall.at(wall.length()) - Complex(0, 1)) < 1e-9); // the last wall is flat: straight up, by the distance
      // the corner's column ends in the outer surface's own corner
      const auto c = wall.corners()[0].at;
      std::size_t k = 0;
      while (r.nodes[k] != c)
        ++k;
      double sharp = 1;
      for (const auto & j : around.joints())
        if (j.turn > 0.1)
          sharp = std::min(sharp, std::abs(around.at(j.at) - g.at(k, g.up - 1)));
      std::printf("  the corner's column ends %.1e from the outer surface's corner\n", sharp);
      CHECK(sharp < 0.05 || other == &normals); // smoothing may carry it aside
    }
  std::printf("  against the field's mesh: wall nodes %.1e; first cells against what was asked %.1e; off the outer surface %.1e\n", wall_off, first, outer);
  CHECK(wall_off == 0 && first < 1e-4 && outer < 1e-10);
  // rounding the layers over the corner does not reach the axis
  const double axis = axis_angle(field.levels[1], false);
  std::printf("  the field's mesh, level 1: axis %.3f\n", axis);
  CHECK(axis < 0.03);
  CHECK(refuses([&] { smoothed_normals(wall, around, r.nodes, 1e-3); }, "cross"));
  CHECK(refuses([&] { straight_lines(around, around, r.nodes); }, "open wall"));
}

} // namespace

int main(int argc, char ** argv)
{
  return run_tests(argc, argv, {{"shape", shape}, {"radii", radii}, {"alike", alike}});
}
