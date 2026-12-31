// The shell of straight columns over a surface, and the field in it: against geometry, and against the exact field between spheres and between confocal ellipsoids.

#include "check.h"
#include "columns.h"
#include "confocal.h"
#include "exact.h"
#include "faults.h"
#include "volume.h"

#include "libmesh/boundary_info.h"
#include "libmesh/elem.h"
#include "libmesh/replicated_mesh.h"

#include <array>
#include <cmath>
#include <map>
#include <memory>
#include <numeric>

using namespace libMesh;
using meshgen::Ellipsoid;
using meshgen::ShellField;
using meshgen::Sphere;
using meshgen::Volume;

namespace
{

void columns(const Parallel::Communicator &)
{
  const Ellipsoid body(ellipsoids.axes), outer(ellipsoids.around());
  const auto wall = meshgen::cubed(body, 6)[0];
  const auto h = meshgen::fractions(5, 1e-3);
  const Volume v = meshgen::straight_columns(wall, body, outer, h);
  CHECK(v.columns == wall.points.size() && v.up == 6 && v.quads == wall.quads && v.points.size() == 6 * v.columns);
  bool feet = true;
  double turned = 0, off = 0, uneven = 0;
  for (std::size_t i = 0; i < v.columns; ++i)
    {
      const Point way = v.at(i, 5) - v.at(i, 0);
      feet = feet && v.at(i, 0) == wall.points[i];
      turned = std::max(turned, meshgen::degrees_between(way, body.normal(v.at(i, 0))));
      off = std::max(off, std::abs(outer.beyond(v.at(i, 5))));
      for (int j = 1; j < 5; ++j)
        uneven = std::max(uneven, (v.at(i, j) - v.at(i, 0) - way * h[j]).norm());
    }
  CHECK(feet && turned < 1e-12 && off < 1e-15 && uneven < 1e-15);
  CHECK(v.layer(5).points[7] == v.at(7, 5) && v.layer(0).points == wall.points && meshgen::look_over(v.layer(3)).faults.empty());

  // out of a sphere of radius 5 from (3, 0, 0): 4 square to the radius, 2 along it, 8 back
  const Sphere five(5);
  CHECK(std::abs(meshgen::way_out(five, Point(3, 0, 0), Point(0, 1, 0)) - 4) < 1e-14);
  CHECK(std::abs(meshgen::way_out(five, Point(3, 0, 0), Point(1, 0, 0)) - 2) < 1e-14);
  CHECK(std::abs(meshgen::way_out(five, Point(3, 0, 0), Point(-1, 0, 0)) - 8) < 1e-14);
}

/// Sound, its side sets where they are to be, and its volume the shape's by second order.
void solid(const Parallel::Communicator & comm)
{
  const Sphere body(1), outer(2);
  double off[2];
  for (const int k : {0, 1})
    {
      const unsigned int n = 8 << k, up = 4 << k;
      const Volume v = meshgen::straight_columns(meshgen::cubed(body, n)[0], body, outer, meshgen::fractions(up, 0));
      ReplicatedMesh mesh(comm);
      v.fill(mesh);
      const auto r = meshgen::look_over(mesh);
      CHECK(r.faults.empty() && r.boundary_sides == 12 * n * n && mesh.n_elem() == 6 * n * n * up);
      std::map<boundary_id_type, std::size_t> sides;
      bool right = true;
      for (const auto & [cell, side, set] : mesh.get_boundary_info().build_side_list())
        {
          ++sides[set];
          const auto s = mesh.elem_ref(cell).side_ptr(side);
          for (const auto & node : s->node_ref_range())
            right = right && std::abs(node.norm() - (set == meshgen::wall_side ? 1 : 2)) < 1e-14;
        }
      CHECK(right && sides.size() == 2 && sides[meshgen::wall_side] == 6 * n * n && sides[meshgen::outer_side] == 6 * n * n);
      double volume = 0;
      for (const auto * e : mesh.element_ptr_range())
        volume += e->volume();
      off[k] = std::abs(volume / (4 * pi / 3 * 7) - 1);
    }
  printf("  the volume is off by %.2e %.2e, order %.2f\n", off[0], off[1], std::log2(off[0] / off[1]));
  CHECK(off[1] < 2e-2 && std::log2(off[0] / off[1]) > 1.9);
}

/// The field and its direction on three shells, against the exact ones, and their orders.
void field(const Parallel::Communicator & comm, const Confocal & exact, const meshgen::Shape & body, const meshgen::Shape & outer, double largest, double typical, double typical_order)
{
  const int sizes[3] = {8, 16, 24};
  double phi[3], way[3], most[3];
  for (int k = 0; k < 3; ++k)
    {
      const ShellField f(comm, meshgen::cubed(body, sizes[k])[0], body, outer, {unsigned(sizes[k]), 1e-4});
      const auto & v = f.shell;
      double sum = 0, off_ends = 0;
      phi[k] = most[k] = 0;
      for (std::size_t n = 0; n < v.points.size(); ++n)
        {
          const double off = meshgen::degrees_between(f.direction[n], exact.way(v.points[n]));
          phi[k] = std::max(phi[k], std::abs(f.phi[n] - exact.phi(v.points[n])));
          if (n < v.columns || n >= v.node(0, v.up - 1))
            off_ends = std::max(off_ends, off);
          else
            most[k] = std::max(most[k], off), sum += off * off;
        }
      way[k] = std::sqrt(sum / (v.points.size() - 2 * v.columns));
      CHECK(off_ends < 1e-6); // the exact normal, where the field is constant
      CHECK(f.recovered_off_wall > 0 && f.recovered_off_outer > 0);
      printf("  %2d: the field is off by %.2e, its direction by %.4f degrees r.m.s. and %.3f at most; before it is set right, by %.3f on the wall and %.3f outside\n", sizes[k], phi[k],
             way[k], most[k], f.recovered_off_wall, f.recovered_off_outer);
    }
  const auto order = [&](const double * e) { return std::log(e[1] / e[2]) / std::log(double(sizes[2]) / sizes[1]); };
  printf("  orders: field %.2f, direction %.2f r.m.s. and %.2f at most\n", order(phi), order(way), order(most));
  CHECK(order(phi) > 1.8 && order(way) > typical_order);
  CHECK(way[2] < typical && most[2] < largest);
}

void between_spheres(const Parallel::Communicator & comm) { field(comm, spheres, Sphere(1), Sphere(2), 0.4, 0.06, 1.45); } // beside a cube's corners it is off by the first order: test_march.C

void between_ellipsoids(const Parallel::Communicator & comm) { field(comm, ellipsoids, Ellipsoid(ellipsoids.axes), Ellipsoid(ellipsoids.around()), 0.45, 0.07, 1.8); }

/// What the exact field is checked by: the gradient of phi is along `way`, a line is square to its levels, and the spheres' is (1 - 1/r) / (1 - 1/2).
void exact_field(const Parallel::Communicator &)
{
  for (const Confocal * f : {&ellipsoids, &spheres})
    for (const Point & d : {Point(Point(1, 2, 3).unit()), Point(Point(-3, 1, 0.5).unit()), Point(0, 0.6, -0.8)})
      {
        const Point X(f->axes(0) * d(0), f->axes(1) * d(1), f->axes(2) * d(2)), x = f->line(X, 1.3);
        const double h = 1e-4;
        Point g;
        for (int i = 0; i < 3; ++i)
          {
            Point e;
            e(i) = h;
            g(i) = (f->phi(x + e) - f->phi(x - e)) / (2 * h);
          }
        CHECK(std::abs(f->level(x) - 1.3) < 1e-12 && meshgen::degrees_between(g, f->way(x)) < 1e-5);
        CHECK(meshgen::degrees_between(f->line(X, 1.3 + h) - f->line(X, 1.3 - h), f->way(x)) < 1e-5);
        CHECK(std::abs(f->phi(X)) < 1e-12 && std::abs(f->phi(f->line(X, f->t)) - 1) < 1e-12);
      }
  CHECK(std::abs(spheres.phi(Point(0, 1.5, 0)) - (1 - 1 / 1.5) / 0.5) < 1e-12);
}

void refusals(const Parallel::Communicator & comm)
{
  const Sphere one(1), two(2);
  const auto wall = meshgen::cubed(one, 4)[0];
  CHECK(refuses([&] { meshgen::straight_columns(wall, one, Sphere(0.9), {0, 1}); }, "is not inside the outer surface"));
  CHECK(refuses([&] { meshgen::straight_columns(wall, one, two, {0, 0.5}); }, "from 0 to 1"));
  CHECK(refuses([&] { meshgen::way_out(one, Point(2, 0, 0), Point(1, 0, 0)); }, "starts inside"));
  Volume none;
  ReplicatedMesh mesh(comm);
  CHECK(refuses([&] { none.fill(mesh); }, "a volume has quads"));
  CHECK(refuses([&] { none.layer(0); }, "no such layer"));
  auto folded = wall; // a node carried over its neighbour: the shell turns over there
  folded.points[folded.quads[0][0]] = one.onto(folded.points[folded.quads[0][2]] * 1.2 - folded.points[folded.quads[0][0]] * 0.2);
  CHECK(refuses([&] { ShellField(comm, folded, one, two, {4, 1e-2}); }, "the shell of straight columns has"));
  auto open = wall;
  open.quads.pop_back();
  CHECK(refuses([&] { ShellField(comm, open, one, two, {4, 1e-2}); }, "quads, not two"));
}

} // namespace

int main(int argc, char ** argv)
{
  return run_tests(argc, argv,
                   {{"straight columns", columns},
                    {"a solid shell", solid},
                    {"the exact field", exact_field},
                    {"the field between spheres", between_spheres},
                    {"the field between ellipsoids", between_ellipsoids},
                    {"refusals", refusals}});
}
