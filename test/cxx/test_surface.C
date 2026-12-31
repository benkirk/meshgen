// A surface of quads in space: the builder against what geometry and topology say, the shapes against what a nearest point is, and each fault, planted,
// reported as that fault and as nothing else.

#include "check.h"
#include "mesh_file.h"
#include "shapes.h"
#include "surface.h"

#include "libmesh/mesh_generation.h"
#include "libmesh/replicated_mesh.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <memory>
#include <numeric>
#include <set>

using namespace libMesh;
using meshgen::Ellipsoid;
using meshgen::Sphere;
using meshgen::Surface;
using Kind = meshgen::SurfaceFaultKind;

namespace
{

const Point semi(2, 1, 0.7);

std::vector<std::unique_ptr<meshgen::Shape>> shapes()
{
  std::vector<std::unique_ptr<meshgen::Shape>> out;
  out.push_back(std::make_unique<Sphere>(1.5));
  out.push_back(std::make_unique<Ellipsoid>(semi));
  return out;
}

double volume(const Surface & s)
{
  double v = 0;
  for (const auto & q : s.quads)
    v += (s.points[q[0]] + s.points[q[1]] + s.points[q[2]] + s.points[q[3]]) * (s.points[q[2]] - s.points[q[0]]).cross(s.points[q[3]] - s.points[q[1]]) / 24;
  return v;
}

void built(const Parallel::Communicator &)
{
  for (const auto & shape : shapes())
    for (const unsigned int n : {1u, 2u, 3u, 8u})
      {
        const Surface s = meshgen::cubed(*shape, n).at(0);
        const auto r = meshgen::look_over(s);
        CHECK(r.faults.empty() && r.pieces == 1);
        CHECK(s.points.size() == 6 * n * n + 2 && s.quads.size() == 6 * n * n && r.edges == 12 * n * n); // V - E + F = 2
        CHECK(meshgen::off_shape(s, *shape) <= 1e-12 * shape->size());
        std::vector<int> quads(s.points.size());
        for (const auto & q : s.quads)
          for (const auto i : q)
            ++quads[i];
        CHECK(std::count(quads.begin(), quads.end(), 3) == 8 && std::count(quads.begin(), quads.end(), 4) == long(s.points.size()) - 8);
        // each quad faces the way the shape does
        double least = 1;
        for (const auto & q : s.quads)
          {
            const Point middle = (s.points[q[0]] + s.points[q[1]] + s.points[q[2]] + s.points[q[3]]) / 4;
            least = std::min(least, (s.points[q[2]] - s.points[q[0]]).cross(s.points[q[3]] - s.points[q[1]]).unit() * shape->normal(middle));
          }
        CHECK(least > (n > 2 ? 0.9 : 0.5));
      }
}

/// The area and the volume come to the shape's own, by second order.
void measures(const Parallel::Communicator &)
{
  // a spheroid of semi-axes 1, 1 and c > 1: 2 pi (1 + c / e asin e), e^2 = 1 - 1 / c^2
  const double c = 1.6, e = std::sqrt(1 - 1 / (c * c));
  const Sphere ball(1.5);
  const Ellipsoid egg(Point(1, 1, c));
  const std::tuple<const meshgen::Shape *, double, double> all[] = {{&ball, 4 * pi * 2.25, 4 * pi / 3 * 3.375}, {&egg, 2 * pi * (1 + c / e * std::asin(e)), 4 * pi / 3 * c}};
  for (const auto & [shape, area, inside] : all)
    {
      double off[2][3];
      int k = 0;
      for (const auto & s : meshgen::cubed(*shape, 32, 3))
        {
          const auto a = meshgen::areas(s);
          off[0][k] = std::abs(std::accumulate(a.begin(), a.end(), 0.) / area - 1), off[1][k++] = std::abs(volume(s) / inside - 1);
        }
      for (const auto & o : off)
        {
          printf("  off by %.2e %.2e %.2e, orders %.2f %.2f\n", o[0], o[1], o[2], std::log2(o[0] / o[1]), std::log2(o[1] / o[2]));
          CHECK(o[2] < 3e-3 && std::log2(o[0] / o[1]) > 1.9 && std::log2(o[1] / o[2]) > 1.95);
        }
    }
}

/// The nodes of a coarser level are the finer one's first, to the bit, and its quads are each four of the finer one's.
void nested(const Parallel::Communicator &)
{
  for (const auto & shape : shapes())
    {
      auto levels = meshgen::cubed(*shape, 12, 3);
      CHECK(levels.size() == 3 && levels[0].quads.size() == 6 * 9 && levels[2].quads.size() == 6 * 144);
      levels.push_back(meshgen::split(levels.back(), *shape));
      CHECK(meshgen::look_over(levels[3]).faults.empty() && levels[3].quads.size() == 6 * 576 && meshgen::off_shape(levels[3], *shape) <= 1e-12 * shape->size());
      for (std::size_t l = 0; l + 1 < levels.size(); ++l)
        {
          const auto &coarse = levels[l], &fine = levels[l + 1];
          CHECK(std::equal(coarse.points.begin(), coarse.points.end(), fine.points.begin()));
          std::vector<int> held(coarse.points.size()), has(coarse.points.size()); // the quads at each node are as many on both
          std::size_t two = 0;
          for (const auto & q : coarse.quads)
            for (const auto i : q)
              ++held[i];
          for (const auto & q : fine.quads)
            for (const auto i : q)
              if (i < coarse.points.size())
                ++has[i];
              else
                ++two;
          CHECK(held == has && two == 3 * fine.quads.size()); // one corner of each finer quad is a coarser node
        }
      // the cube's own finest level, built with levels and without: the same places
      auto a = levels[2].points, b = meshgen::cubed(*shape, 12)[0].points;
      std::sort(a.begin(), a.end()), std::sort(b.begin(), b.end());
      CHECK(a == b);
    }
}

/// A cube's 48 symmetries take a sphere's nodes to nodes.
void symmetric(const Parallel::Communicator &)
{
  const Surface s = meshgen::cubed(Sphere(1), 7)[0];
  int p[3] = {0, 1, 2};
  double most = 0;
  do
    for (int signs = 0; signs < 8; ++signs)
      for (const auto & x : s.points)
        {
          Point y;
          for (int k = 0; k < 3; ++k)
            y(k) = x(p[k]) * (signs >> k & 1 ? -1 : 1);
          double near = 1;
          for (const auto & z : s.points)
            near = std::min(near, (z - y).norm());
          most = std::max(most, near);
        }
  while (std::next_permutation(p, p + 3));
  CHECK(most < 1e-15);
}

void nearest(const Parallel::Communicator &)
{
  for (const auto & shape : shapes())
    {
      const Surface s = meshgen::cubed(*shape, 6)[0]; // with nodes on the planes of symmetry and on the axes
      for (const auto & y : s.points)
        for (const double t : {-0.2, -1e-6, 0., 1e-9, 0.3, 50.}) // the least radius of curvature is 0.7^2 / 2 = 0.245
          {
            const Point x = y + shape->normal(y) * t, back = shape->onto(x);
            CHECK((back - y).norm() < 1e-13 * std::max(1., t) && std::abs(shape->beyond(back)) < 1e-15);
            CHECK(t == 0 || (shape->beyond(x) > 0) == (t > 0));
          }
    }
  // the normal is square to the shape: to a chord across the point, whose middle is off it by the second order only
  const Ellipsoid egg(semi);
  const Surface round = meshgen::cubed(Sphere(1), 5)[0];
  for (const auto & d : round.points)
    {
      const Point y = egg.image(d), side = d.cross(std::abs(d(0)) < 0.6 ? Point(1, 0, 0) : Point(0, 1, 0)).unit();
      const double h = 1e-4;
      for (const auto & way : {side, Point(d.cross(side))})
        CHECK(std::abs((egg.image(d * std::cos(h) + way * std::sin(h)) - egg.image(d * std::cos(h) - way * std::sin(h))).unit() * egg.normal(y)) < 1e-12);
    }
}

void across(const Parallel::Communicator &)
{
  const Surface s = meshgen::cubed(Ellipsoid(semi), 4)[0];
  const auto n = meshgen::neighbours(s);
  bool good = n.size() == s.quads.size();
  for (std::size_t q = 0; q < n.size(); ++q)
    for (unsigned int e = 0; e < 4; ++e)
      {
        const auto [r, f] = n[q][e];
        good = good && r != q && n[r][f].quad == q && n[r][f].edge == e && s.quads[r][f] == s.quads[q][(e + 1) % 4] && s.quads[r][(f + 1) % 4] == s.quads[q][e];
      }
  CHECK(good);
  auto open = s, turned = s;
  open.quads.pop_back();
  std::reverse(turned.quads[3].begin(), turned.quads[3].end());
  CHECK(refuses([&] { meshgen::neighbours(open); }, "has 1 quads, not two"));
  CHECK(refuses([&] { meshgen::neighbours(turned); }, "face opposite ways"));
}

/// Whether these are all the faults there are.
bool only(const Surface & s, const std::map<Kind, std::size_t> & wanted)
{
  const auto r = meshgen::look_over(s);
  std::map<Kind, std::size_t> found;
  for (const auto & f : r.faults)
    ++found[f.kind];
  if (found != wanted)
    for (const auto & [kind, n] : found)
      std::cerr << "  found " << n << ": " << meshgen::words(kind) << std::endl;
  return found == wanted;
}

void faults(const Parallel::Communicator &)
{
  const Surface s = meshgen::cubed(Sphere(1), 4)[0];
  const std::size_t N = s.points.size(), Q = s.quads.size();
  {
    auto t = s; // a quad gone
    t.quads.erase(t.quads.begin() + 5);
    CHECK(only(t, {{Kind::open_edge, 4}}));
  }
  {
    auto t = s; // one there twice
    t.quads.push_back(t.quads[5]);
    CHECK(only(t, {{Kind::crowded_edge, 4}}));
  }
  {
    auto t = s; // one turned over, by its order
    std::reverse(t.quads[5].begin(), t.quads[5].end());
    CHECK(only(t, {{Kind::turned_edge, 4}}));
    const auto r = meshgen::look_over(t);
    CHECK(std::all_of(r.faults.begin(), r.faults.end(), [&](const auto & f) {
      return f.nodes.size() == 2 && std::count(s.quads[5].begin(), s.quads[5].end(), f.nodes[0]) == 1 && std::count(s.quads[5].begin(), s.quads[5].end(), f.nodes[1]) == 1;
    }));
  }
  {
    auto t = s; // all of them: closed, and facing inward
    for (auto & q : t.quads)
      std::reverse(q.begin(), q.end());
    CHECK(only(t, {{Kind::inward_piece, 1}}));
    for (auto & x : t.points) // far from the origin too, on either side of it
      x += Point(100, -50, 20);
    CHECK(only(t, {{Kind::inward_piece, 1}}));
    for (auto & x : t.points)
      x += Point(-200, 100, -40);
    CHECK(only(t, {{Kind::inward_piece, 1}}));
  }
  {
    auto t = s; // a hollow: a smaller sphere inside that faces its own middle
    for (std::size_t i = 0; i < N; ++i)
      t.points.push_back(s.points[i] * 0.5);
    for (auto q : s.quads)
      {
        for (auto & i : q)
          i += N;
        t.quads.push_back(q);
      }
    CHECK(only(t, {}) && meshgen::look_over(t).pieces == 2); // two bodies, as far as a surface tells
    for (std::size_t q = Q; q < 2 * Q; ++q)
      std::reverse(t.quads[q].begin(), t.quads[q].end());
    CHECK(only(t, {{Kind::inward_piece, 1}}));
    CHECK(meshgen::look_over(t).faults[0].quad >= Q);
  }
  {
    auto t = s; // two spheres that share one node
    const Point at = s.points[0];
    for (std::size_t i = 1; i < N; ++i)
      t.points.push_back(at * 2 - s.points[i]);
    for (auto q : s.quads)
      {
        for (auto & i : q)
          i = i == 0 ? 0 : i + N - 1;
        std::reverse(q.begin(), q.end()); // a point's mirror image turns it inside out
        t.quads.push_back(q);
      }
    CHECK(only(t, {{Kind::pinched_node, 1}}));
    CHECK(meshgen::look_over(t).faults[0].nodes == std::vector<dof_id_type>{0});
  }
  {
    auto t = s; // the same place for two spheres, each with nodes of its own there
    const Point at = s.points[0];
    for (std::size_t i = 0; i < N; ++i)
      t.points.push_back(i == 0 ? at * (1 + 1e-9) : at * 2 - s.points[i]);
    for (auto q : s.quads)
      {
        for (auto & i : q)
          i += N;
        std::reverse(q.begin(), q.end());
        t.quads.push_back(q);
      }
    CHECK(only(t, {{Kind::coincident_nodes, 1}}));
    CHECK(meshgen::look_over(t).faults[0].nodes == (std::vector<dof_id_type>{0, dof_id_type(N)}));
  }
  {
    auto t = s;
    t.points.push_back(Point(3, 0, 0));
    CHECK(only(t, {{Kind::unused_node, 1}}));
    CHECK(meshgen::look_over(t).faults[0].nodes == std::vector<dof_id_type>{dof_id_type(N)});
  }
}

/// A corner moved over the quad's diagonal turns it over there; onto it, it is flat.
void corners(const Parallel::Communicator &)
{
  // a cube of one quad a face, one corner moved within the top's plane: the top alone is hurt by it, the sides only lean
  Surface s = meshgen::cubed(Sphere(std::sqrt(3.)), 1)[0];
  CHECK(only(s, {}) && std::abs(meshgen::look_over(s).smallest_corner - 1) < 1e-14); // a cube: all square
  const auto corner = std::find_if(s.points.begin(), s.points.end(), [](const Point & x) { return x(0) > 0 && x(1) > 0 && x(2) > 0; }) - s.points.begin();
  const auto smallest = [&](const Point & x) {
    s.points[corner] = x;
    return meshgen::look_over(s).smallest_corner;
  };
  CHECK(smallest(Point(0.1, 0.1, 1)) > 0);
  CHECK(std::abs(smallest(Point(0, 0, 1))) < 1e-14 && only(s, {{Kind::bad_quad, 1}})); // on the diagonal: straight at that corner
  CHECK(smallest(Point(-0.1, -0.1, 1)) < 0 && only(s, {{Kind::bad_quad, 1}}));
  const Surface good = meshgen::cubed(Sphere(1), 3)[0];
  Surface t = good; // a node pulled onto its neighbour: an edge of no length
  t.points[t.quads[0][0]] = t.points[t.quads[0][1]];
  const auto r = meshgen::look_over(t);
  CHECK(r.count(Kind::coincident_nodes) == 1 && r.count(Kind::bad_quad) >= 2 && r.count(Kind::open_edge) == 0);
}

void files(const Parallel::Communicator & comm)
{
  const Surface s = meshgen::cubed(Ellipsoid(semi), 5)[0];
  ReplicatedMesh out(comm), in(comm), nine(comm);
  s.fill(out);
  meshgen::write_mesh(out, "surface.e");
  meshgen::read_mesh(in, "surface.e");
  const Surface back = meshgen::surface_of(in);
  CHECK(back.points == s.points && back.quads == s.quads); // to the bit
  CHECK(meshgen::look_over(back).faults.empty() && meshgen::off_shape(back, Ellipsoid(semi)) < 2e-12);
  build(nine, QUAD9, {1, 2, 2, 0}, 4);
  CHECK(refuses([&] { meshgen::surface_of(nine); }, "QUAD9"));
  CHECK(refuses([&] { s.fill(out); }, "not empty"));
}

void refusals(const Parallel::Communicator &)
{
  const Sphere ball(1);
  CHECK(refuses([&] { Sphere(0); }, "above 0"));
  CHECK(refuses([&] { Ellipsoid(Point(1, 0, 1)); }, "above 0"));
  CHECK(refuses([&] { ball.onto(Point()); }, "no single nearest"));
  CHECK(refuses([&] { Ellipsoid(semi).onto(Point()); }, "no single nearest"));
  CHECK(refuses([&] { Ellipsoid(semi).onto(Point(1.7, 0, 0)); }, "no single nearest")); // on the long axis it is single from (4 - 0.49) / 2 = 1.755 on
  CHECK((Ellipsoid(semi).onto(Point(1.8, 0, 0)) - Point(2, 0, 0)).norm() < 1e-14);
  CHECK(refuses([&] { meshgen::cubed(ball, 6, 3); }, "halves down"));
  CHECK(refuses([&] { meshgen::cubed(ball, 0); }, "one quad or more"));
  Surface s = meshgen::cubed(ball, 2)[0], none;
  CHECK(refuses([&] { meshgen::look_over(none); }, "no quads"));
  s.points[4](1) = std::nan("");
  CHECK(refuses([&] { meshgen::look_over(s); }, "node 4 has a coordinate that is not a number"));
  s = meshgen::cubed(ball, 2)[0], s.quads[7][2] = 99;
  CHECK(refuses([&] { meshgen::look_over(s); }, "quad 7 has a node 99 that is not there"));
}

} // namespace

int main(int argc, char ** argv)
{
  return run_tests(argc, argv,
                   {{"a cube's faces on a sphere and an ellipsoid", built},
                    {"area and volume", measures},
                    {"nested levels", nested},
                    {"a cube's symmetries", symmetric},
                    {"nearest points and normals", nearest},
                    {"neighbours", across},
                    {"each fault, planted", faults},
                    {"a flat corner and one turned over", corners},
                    {"to a file and back", files},
                    {"refusals", refusals}});
}
