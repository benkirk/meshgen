// Volumes grown from a surface: no faults on any level, nodes on their shapes, levels that share their nodes to the bit, the cube's symmetries, and layers as they were asked for.

#include "check.h"
#include "confocal.h"
#include "exact.h"
#include "faults.h"
#include "grow.h"
#include "mesh_file.h"
#include "spacing.h"

#include "libmesh/node.h"
#include "libmesh/replicated_mesh.h"

#include <algorithm>
#include <cmath>
#include <map>

using namespace libMesh;
using meshgen::Ellipsoid;
using meshgen::GrowRequest;
using meshgen::Sphere;
using meshgen::Volume;

namespace
{

const Ellipsoid egg(ellipsoids.axes), around(ellipsoids.around());
const Sphere one(1), two(2);

GrowRequest request(const meshgen::Shape & body, const meshgen::Shape & outer, unsigned int across, unsigned int levels, double first)
{
  GrowRequest r{meshgen::cubed(body, across, levels), body, outer};
  r.first = [first](const Point &) { return first; };
  r.growth = 1.5, r.layers = across, r.named = levels - 1;
  return r;
}

meshgen::MeshReport looked_over(const Parallel::Communicator & comm, const Volume & v)
{
  ReplicatedMesh mesh(comm);
  v.fill(mesh);
  return meshgen::look_over(mesh);
}

/// The bars V1 and V2 of the sprint, on meshes that are small
void family(const Parallel::Communicator & comm)
{
  struct Case
  {
    const meshgen::Shape &body, &outer;
    double shortest; // the way between them
  };
  for (const auto & [body, outer, shortest] : {Case{one, two, 1.}, Case{egg, around, 0.74}})
    {
      const auto r = request(body, outer, 24, 3, 1e-4 * shortest);
      const auto g = meshgen::grow(comm, r);
      CHECK(g.levels.size() == 3 && g.columns.size() == r.walls[2].points.size());
      for (std::size_t l = 0; l < 3; ++l)
        {
          const auto & v = g.levels[l];
          const auto report = looked_over(comm, v);
          printf("  level %zu: %zu nodes, smallest scaled Jacobian %.3f\n", l, v.points.size(), report.smallest_scaled_jacobian);
          CHECK(report.faults.empty() && report.smallest_scaled_jacobian > 0.4 && report.boundary_sides == 2 * v.quads.size());
          CHECK(v.up == (6u << l) + 1 && v.columns == r.walls[l].points.size() && v.quads == r.walls[l].quads && v.points.size() == v.columns * v.up);
          CHECK(v.layer(0).points == r.walls[l].points);
          CHECK(meshgen::off_shape(v.layer(0), body) <= 1e-12 * body.size() && meshgen::off_shape(v.layer(v.up - 1), outer) <= 1e-12 * body.size());
          if (l == 0)
            continue;
          const auto & w = g.levels[l - 1];
          bool same = true;
          for (unsigned int j = 0; j < w.up; ++j)
            for (std::size_t i = 0; i < w.columns; ++i)
              same = same && w.at(i, j) == v.at(i, 2 * j);
          CHECK(same);
        }
    }
}

/// The bar V4: a cube's 48 symmetries take a sphere's volume to itself, and the lines are radii.
void symmetric(const Parallel::Communicator & comm)
{
  const auto g = meshgen::grow(comm, request(one, two, 12, 1, 1e-2));
  const auto & v = g.levels[0];
  std::map<std::array<long, 3>, std::size_t> foot;
  const auto key = [](const Point & x) { return std::array<long, 3>{std::lround(x(0) * 1e9), std::lround(x(1) * 1e9), std::lround(x(2) * 1e9)}; };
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
          for (unsigned int j = 0; j < v.up; ++j)
            most = std::max(most, (image(v.at(i, j)) - v.at(foot.at(key(image(v.at(i, 0)))), j)).norm());
      }
  while (std::next_permutation(p, p + 3));
  double off = 0, spacing = 0;
  for (std::size_t i = 0; i < v.columns; ++i)
    off = std::max(off, (v.at(i, v.up - 1) - v.at(i, 0) * 2).norm());
  for (const auto & q : v.quads)
    spacing += 2 * (v.at(q[0], 0) - v.at(q[1], 0)).norm() / v.quads.size();
  printf("  the symmetries are kept to %.1e; the ends are off the radii by %.4f of a spacing\n", most, off / spacing);
  CHECK(most < 1e-8 && off < 0.05 * spacing);
}

/// The layers: the first cell as asked where it varies, on the level it is named on; no cell more than the growth times the next; the columns' points on their curves.
void layers(const Parallel::Communicator & comm)
{
  auto r = request(egg, around, 16, 2, 0);
  const auto first = [](const Point & x) { return 1e-3 * std::exp(0.3 * x(0)); };
  r.first = first, r.neighbours = 1.2, r.growth = 1.25, r.named = 0, r.layers = 28;
  const auto g = meshgen::grow(comm, r);
  const auto & coarse = g.levels[0];
  CHECK(coarse.up == 29 && g.levels[1].up == 57);
  double off = 0, away = 0;
  for (std::size_t i = 0; i < coarse.columns; ++i)
    off = std::max(off, std::abs((coarse.at(i, 1) - coarse.at(i, 0)).norm() / first(coarse.at(i, 0)) - 1));
  for (std::size_t i = 0; i < g.columns.size(); ++i)
    {
      away = std::max(away, (g.columns[i].points.back() - g.levels[1].at(i, 56)).norm());
      const auto s = g.columns[i].s;
      CHECK(std::is_sorted(s.begin(), s.end(), std::less_equal<>()));
    }
  const auto m = meshgen::measure(coarse);
  printf("  first cells within %.1e of what was asked, growth %.4f; skew %.2f degrees at most, %.2f r.m.s.\n", off, m.growth, m.skew, m.skew_rms);
  CHECK(off < 1e-4 && away == 0 && m.growth < 1.25 * (1 + 1e-3) && m.growth > 1.1);
}

/// Beside straight columns the lines meet the layers squarely. Between spheres both are radii.
void beside_straight(const Parallel::Communicator & comm)
{
  const auto r = request(egg, around, 24, 1, 1e-3);
  const auto lines = meshgen::measure(meshgen::grow(comm, r).levels[0]);
  const auto g = meshgen::lay(r, meshgen::straight(r));
  const auto normals = meshgen::measure(g.levels[0]);
  printf("  skew on the outer surface: %.2f degrees at most on lines, %.2f on straight columns\n", lines.outer_skew, normals.outer_skew);
  CHECK(looked_over(comm, g.levels[0]).faults.empty() && lines.outer_skew < 0.5 * normals.outer_skew);
  // the straight ones' skew outside is the angle between the two bodies' normals, but for the quads' own bend
  double angle = 0;
  for (const auto & c : g.columns)
    angle = std::max(angle, meshgen::degrees_between(c.along[0], around.normal(c.points.back())));
  CHECK(std::abs(angle - normals.outer_skew) < 3);
  // between spheres a straight column is square to the true surface, and what is left is that a quad is flat: the first order
  double left[2];
  for (const int k : {0, 1})
    {
      const auto s = request(one, two, 8 << k, 1, 5e-2 / (1 << k));
      left[k] = meshgen::measure(meshgen::lay(s, meshgen::straight(s)).levels[0]).outer_skew;
    }
  CHECK(left[1] < 6 && std::abs(left[0] / left[1] - 2) < 0.1);
}

/// What is measured, on surfaces and volumes whose measures are known
void measures(const Parallel::Communicator &)
{
  // a box, 1 by 2 by 3: faces of 2, 3 and 6, two of each
  meshgen::Surface box = meshgen::cubed(Sphere(std::sqrt(3.)), 1)[0];
  for (auto & x : box.points)
    x = Point(x(0) / 2, x(1), x(2) * 1.5);
  const auto e = meshgen::evenness(box);
  CHECK(std::abs(e.extremes - 3) < 1e-12 && std::abs(e.neighbours - 3) < 1e-12 && std::abs(e.variation - std::sqrt(26. / 9) / (11. / 3)) < 1e-12);
  // the box grown by layers of 1, 2 and 3 to its likeness: each column leaves a corner of the box along (x, y, z) of its own
  Volume v;
  v.quads = box.quads, v.columns = 8, v.up = 4;
  for (const double by : {1., 2., 4., 7.})
    for (const auto & x : box.points)
      v.points.push_back(x * by);
  const auto m = meshgen::measure(v);
  const double diagonal = std::sqrt(0.25 + 1 + 2.25); // the angle between the diagonal and the normal of the face that is nearest to square with it, and farthest
  CHECK(std::abs(m.skew - std::acos(0.5 / diagonal) * 180 / pi) < 1e-10 && std::abs(m.outer_skew - m.skew) < 1e-10 && std::abs(m.growth - 2) < 1e-12);
  const double all = std::pow(std::acos(0.5 / diagonal), 2) + std::pow(std::acos(1 / diagonal), 2) + std::pow(std::acos(1.5 / diagonal), 2);
  CHECK(std::abs(m.skew_rms - std::sqrt(all / 3) * 180 / pi) < 1e-10 && std::abs(m.outer_skew_rms - m.skew_rms) < 1e-10);
  // one quad with a corner raised by h, on columns that are upright but for that corner's, which is square to it: by its edges the normals are (0, 0, 1), (0, -h, 1), (-h, -h, 1) and (-h, 0, 1)
  const double h = 0.3, a = std::atan(h);
  Volume bent;
  bent.quads = {{0, 1, 2, 3}}, bent.columns = 4, bent.up = 2;
  bent.points = {Point(0, 0, -1), Point(1, 0, -1), Point(1 + h, 1 + h, h - 1), Point(0, 1, -1), Point(0, 0, 0), Point(1, 0, 0), Point(1, 1, h), Point(0, 1, 0)};
  const auto c = meshgen::measure(bent);
  CHECK(std::abs(c.skew - a * 180 / pi) < 1e-10 && std::abs(c.skew_rms - std::sqrt(a * a / 2) * 180 / pi) < 1e-10);
}

/// From a surface in a file, made finer by splitting, to a volume in a file
void from_a_file(const Parallel::Communicator & comm)
{
  {
    ReplicatedMesh out(comm);
    meshgen::cubed(egg, 6)[0].fill(out);
    meshgen::write_mesh(out, "wall.e");
  }
  ReplicatedMesh in(comm), grown(comm), back(comm);
  meshgen::read_mesh(in, "wall.e");
  auto r = request(egg, around, 12, 1, 1e-2);
  r.walls = {meshgen::surface_of(in)};
  r.walls.push_back(meshgen::split(r.walls[0], egg));
  r.named = 1;
  const auto g = meshgen::grow(comm, r);
  CHECK(looked_over(comm, g.levels[0]).faults.empty() && looked_over(comm, g.levels[1]).faults.empty());
  g.levels[1].fill(grown);
  meshgen::write_mesh(grown, "volume.e");
  meshgen::read_mesh(back, "volume.e");
  bool same = back.n_nodes() == g.levels[1].points.size() && back.n_elem() == 864 * 12;
  for (const auto * n : back.node_ptr_range())
    same = same && static_cast<const Point &>(*n) == g.levels[1].points[n->id()];
  CHECK(same && meshgen::look_over(back).faults.empty());
}

void refusals(const Parallel::Communicator & comm)
{
  const auto good = request(one, two, 8, 2, 1e-2);
  const auto with = [&](const std::function<void(GrowRequest &)> & change) {
    auto r = good;
    change(r);
    return [&comm, r] { meshgen::grow(comm, r); };
  };
  CHECK(refuses(with([](auto & r) { r.walls.clear(); }), "a wall for each of"));
  CHECK(refuses(with([](auto & r) { r.first = nullptr; }), "a first cell's height"));
  CHECK(refuses(with([](auto & r) { r.layers = 7; }), "must halve down"));
  CHECK(refuses(with([](auto & r) { r.walls[1].quads.pop_back(); }), "the wall of level 1 has 4 faults, the first: edge of one quad only"));
  CHECK(refuses(with([](auto & r) { r.walls[1].points[0] *= 1 + 1e-9; }), "is off its body"));
  CHECK(refuses(with([](auto & r) { std::swap(r.walls[0], r.walls[1]); }), "does not begin with the nodes"));
  CHECK(refuses(with([](auto & r) { r.walls[0] = meshgen::cubed(one, 4)[0], r.walls[1] = meshgen::cubed(one, 8)[0]; }), "does not begin with the nodes"));
  CHECK(refuses(with([](auto & r) { r.first = [](const Point & x) { return x(0); }; }), "is not above 0"));
  CHECK(refuses(with([](auto & r) { r.first = [](const Point & x) { return 1e-2 * std::exp(3 * x(0)); }; }), "differ by a factor"));
  CHECK(refuses(with([](auto & r) { r.first = [](const Point &) { return 1e-5; }; }), "the columns need up to"));
  CHECK(refuses([&] { meshgen::lay(good, {}); }, "one column for each node"));
  // of columns of many lengths, the one that needs the most layers is told, and how many
  auto few = request(egg, around, 8, 1, 1e-4);
  few.growth = 1.05; // slowly, so that the columns' needs are apart
  const auto columns = meshgen::straight(few);
  meshgen::Spacing spacing;
  spacing.first = 1e-4, spacing.growth = few.growth, spacing.layers = few.layers;
  unsigned int most = 0;
  std::size_t at = 0;
  for (std::size_t i = 0; i < columns.size(); ++i)
    if (const auto n = meshgen::fewest_layers(spacing, columns[i].length()); n > most)
      most = n, at = i;
  CHECK(at > 0 && refuses([&] { meshgen::lay(few, columns); }, "up to " + std::to_string(most) + " layers, the most at the wall's node " + std::to_string(at) + ", and have 8"));
}

} // namespace

int main(int argc, char ** argv)
{
  return run_tests(argc, argv,
                   {{"three nested levels", family},
                    {"a cube's symmetries", symmetric},
                    {"the layers", layers},
                    {"beside straight columns", beside_straight},
                    {"measures", measures},
                    {"from a file to a file", from_a_file},
                    {"refusals", refusals}});
}
