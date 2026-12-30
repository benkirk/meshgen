// The gradient at the nodes without columns, two ways, and the distance made of Poisson's field: against fields whose gradient is known, on every
// type of cell. How large the errors are on curved shapes is a finding, in experiments/b4-wall-distance/REPORT.md.

#include "check.h"
#include "field.h"
#include "recover.h"
#include "shapes.h"
#include "smooth.h"

#include "libmesh/elem.h"
#include "libmesh/enum_to_string.h"
#include "libmesh/mesh_generation.h"
#include "libmesh/node.h"

#include <cstdio>
#include <random>

using namespace libMesh;
using namespace meshgen;

namespace
{

using Field = std::function<Real(const Point &)>;

std::vector<Real> at_nodes(const MeshBase & mesh, const Field & f)
{
  std::vector<Real> phi(mesh.max_node_id());
  for (const auto * n : mesh.node_ptr_range())
    phi[n->id()] = f(*n);
  return phi;
}

double worst(const MeshBase & mesh, const std::vector<RealGradient> & found, const std::function<Point(const Point &)> & exact)
{
  double off = 0;
  for (const auto * n : mesh.node_ptr_range())
    off = std::max(off, (found[n->id()] - exact(*n)).norm());
  return off;
}

/// A box of one type of cell, squeezed to `thin` of its height and sheared; its inner nodes moved at random too, unless the cells are quadratic.
void askew(UnstructuredMesh & mesh, ElemType type, double thin)
{
  const bool plane = type == TRI3 || type == QUAD4 || type == QUAD9;
  if (plane)
    MeshTools::Generation::build_square(mesh, 5, 5, 0, 1, 0, 1, type);
  else
    MeshTools::Generation::build_cube(mesh, 4, 4, 4, 0, 1, 0, 1, 0, 1, type);
  std::mt19937 dice(3);
  std::uniform_real_distribution<double> any(-0.03, 0.03);
  for (auto * n : mesh.node_ptr_range())
    {
      Point p = *n;
      if (type != QUAD9)
        p += Point(any(dice), any(dice), plane ? 0 : any(dice));
      p((plane ? 1 : 2)) *= thin;
      static_cast<Point &>(*n) = Point(p(0) + 0.3 * p(1), 0.4 * p(0) + p(1) + 0.2 * p(2), p(2) - (plane ? 0 : 0.3 * p(0)));
    }
}

// A linear field on any cells, askew and to 10 million times longer than tall, is had by both ways; a quadratic one on straight QUAD9. But the least squares
// on QUAD9 only to 10,000: its quadratic needs the square of a cell's height, which round-off in the coordinates drowns at 10 million.
void exact_for_what_they_hold(const Parallel::Communicator & comm)
{
  for (const auto type : {TRI3, QUAD4, QUAD9, TET4, PRISM6, HEX8})
    for (const double thin : {1., 1e-2, 1e-4, 1e-7})
      {
        ReplicatedMesh mesh(comm);
        askew(mesh, type, thin);
        const bool plane = mesh.mesh_dimension() == 2;
        const Point slope(2, -3, plane ? 0 : 5);
        const auto linear = at_nodes(mesh, [&](const Point & p) { return 7 + slope * p; });
        const double a = worst(mesh, gradient_by_least_squares(mesh, linear), [&](const Point &) { return slope; }),
                     b = worst(mesh, gradient_by_elements(mesh, linear), [&](const Point &) { return slope; });
        std::printf("  %s, thin by %g: a linear field's gradient off by %.2g by least squares, %.2g by elements", Utility::enum_to_string(type).c_str(), thin, a, b);
        const bool drowned = type == QUAD9 && thin < 1e-4;
        CHECK((drowned || a < 1e-13 / thin) && b < 1e-13 / thin); // the field's own round-off, 1e-15, over a cell's height
        if (type == QUAD9)
          {
            const auto quadratic = at_nodes(mesh, [](const Point & p) { return p(0) * p(0) - 3 * p(0) * p(1) + 2 * p(1) * p(1) + p(1); });
            const auto exact = [](const Point & p) { return Point(2 * p(0) - 3 * p(1), -3 * p(0) + 4 * p(1) + 1); };
            const double c = worst(mesh, gradient_by_least_squares(mesh, quadratic), exact), d = worst(mesh, gradient_by_elements(mesh, quadratic), exact);
            std::printf("; a quadratic one's by %.2g and %.2g", c, d);
            CHECK((drowned || c < 1e-13 / thin) && d < 1e-13 / thin);
          }
        std::printf("\n");
      }
}

// Cells of two types in one mesh, as a hybrid mesh has them: a square of quads with some of them cut into triangles.
void mixed_cells(const Parallel::Communicator & comm)
{
  ReplicatedMesh mesh(comm);
  mesh.set_mesh_dimension(2), mesh.set_spatial_dimension(2);
  const int n = 6;
  for (int j = 0; j <= n; ++j)
    for (int i = 0; i <= n; ++i)
      mesh.add_point(Point(i + 0.1 * j, 0.01 * j + 0.05 * i), i + (n + 1) * j);
  for (int j = 0; j < n; ++j)
    for (int i = 0; i < n; ++i)
      {
        const dof_id_type a = i + (n + 1) * j, b = a + 1, d = a + n + 1, c = d + 1;
        const auto add = [&](ElemType type, const std::vector<dof_id_type> & nodes) {
          auto * e = mesh.add_elem(Elem::build(type));
          for (std::size_t k = 0; k < nodes.size(); ++k)
            e->set_node(k, mesh.node_ptr(nodes[k]));
        };
        if ((i + j) % 3)
          add(QUAD4, {a, b, c, d});
        else
          add(TRI3, {a, b, c}), add(TRI3, {a, c, d});
      }
  mesh.prepare_for_use();
  const Point slope(1, 4);
  const auto phi = at_nodes(mesh, [&](const Point & p) { return slope * p; });
  CHECK(worst(mesh, gradient_by_least_squares(mesh, phi), [&](const Point &) { return slope; }) < 1e-11);
  CHECK(worst(mesh, gradient_by_elements(mesh, phi), [&](const Point &) { return slope; }) < 1e-11);
}

// Why the weight is 1/d^2. A ring's third layer, 64 columns, cells 10,000 times longer than tall: the slope away from the wall of r - 1, whose own is 1.
// The six neighbours in the columns beside have r - 1 about right but lie L^2 / 2 out of line, much more than a layer. With misses over d, each of the two nodes above and
// below counts 1 and each of the six (L/2)^2 = 0.0024, so 1 / (1 + 6 * 0.0024 / 2) = 0.9928. The first numbers of the sprint's plan.
void the_weight(const Parallel::Communicator & comm)
{
  const int columns = 64;
  const double length = 2 * pi / columns, height = length / 1e4;
  ReplicatedMesh mesh(comm);
  std::vector<Point> wall, outer;
  for (int i = 0; i < columns; ++i)
    wall.push_back(space(std::polar(1., -2 * pi * i / columns))), outer.push_back(wall.back() * (1 + 8 * height));
  const auto of = build_columns(mesh, wall, outer, fractions(8, 0), QUAD4, true);
  const auto phi = at_nodes(mesh, [](const Point & p) { return p.norm() - 1; });
  const auto n = of.node(5, 3);
  const Point out = mesh.point(n).unit();
  const double none = gradient_by_least_squares(mesh, phi, 0)[n] * out, one = gradient_by_least_squares(mesh, phi, 1)[n] * out,
               two = gradient_by_least_squares(mesh, phi)[n] * out, elements = gradient_by_elements(mesh, phi)[n] * out;
  std::printf("  the slope found over the true one: %.5f with no weight, %.5f with 1/d, %.5f with 1/d^2, %.5f by elements\n", none, one, two, elements);
  CHECK(std::abs(none) < 1e-4);
  CHECK(std::abs(one - 0.99283) < 1e-5);
  CHECK(std::abs(two - 1) < 1e-5 && std::abs(elements - 1) < 1e-5);
}

// Over a flat wall, with the other side at height H: phi = H y - y^2 / 2, and the formula gives y. By the exact gradient to round-off, down to the smallest
// heights; by the two gradients on QUAD9, which holds the field, too.
void over_a_flat_wall(const Parallel::Communicator & comm)
{
  const double H = 2;
  std::vector<Real> phi, heights;
  std::vector<RealGradient> g;
  for (const double y : {0., 1e-12, 1e-7, 1e-3, 0.3, 1., 1.9})
    heights.push_back(y), phi.push_back(H * y - y * y / 2), g.push_back(RealGradient(0, H - y));
  const auto exact = poisson_distance(phi, g);
  for (std::size_t k = 0; k < heights.size(); ++k)
    CHECK(std::abs(exact.distance[k] - heights[k]) <= 1e-15 * (heights[k] + 1e-3) && (exact.direction[k] - Point(0, 1)).norm() < 1e-15);
  // where there is no gradient there is no direction; a field below 0 by round-off is at the wall
  const auto odd = poisson_distance({0.5, -1e-18, 0}, {RealGradient(), RealGradient(0, 1), RealGradient()});
  CHECK(odd.distance[0] == 1 && odd.direction[0].norm() == 0 && odd.distance[1] == 0 && odd.distance[2] == 0);
  CHECK(refuses([] { poisson_distance({1}, {}); }, "do not match"));

  ReplicatedMesh mesh(comm);
  std::vector<Point> wall, outer;
  for (int i = 0; i <= 8; ++i)
    wall.push_back(Point(0.5 * i, 0)), outer.push_back(Point(0.5 * i, H));
  std::vector<Real> layers{0}; // the middle nodes halfway, or a cell does not hold a quadratic in y
  const auto corners = fractions(8, 1e-3);
  for (std::size_t k = 1; k < corners.size(); ++k)
    layers.push_back((corners[k - 1] + corners[k]) / 2), layers.push_back(corners[k]);
  build_columns(mesh, wall, outer, layers, QUAD9);
  const auto solved = solve_poisson(mesh);
  for (const bool elements : {false, true})
    {
      const auto found = poisson_distance(solved, elements ? gradient_by_elements(mesh, solved) : gradient_by_least_squares(mesh, solved));
      double off = 0, turned = 0;
      for (const auto * n : mesh.node_ptr_range())
        {
          // at the other side the slope is nothing, and the distance is the root of its square: round-off in the slope counts in full
          off = std::max(off, std::abs(found.distance[n->id()] - (*n)(1)));
          if ((*n)(1) < H - 1e-9)
            turned = std::max(turned, (found.direction[n->id()] - Point(0, 1)).norm());
        }
      std::printf("  by %s: the distance off by %.2g, the direction by %.2g\n", elements ? "elements" : "least squares", off, turned);
      CHECK(off < 1e-10 && turned < 1e-9);
    }
}

// Over a flat wall with nothing beyond, w = exp(-y / e): d is y and the direction is up, however small w is. Where w is not over 0 there is no distance, and that is counted.
void the_smoothed_distance(const Parallel::Communicator &)
{
  const double e = 0.01;
  std::vector<Real> w, heights{0, 1e-12, 1e-3, 0.3, 1, 7};
  std::vector<RealGradient> g;
  for (const double y : heights)
    w.push_back(std::exp(-y / e)), g.push_back(RealGradient(0, -w.back() / e));
  const auto from = smoothed_distance(w, g, e);
  CHECK(from.lost == 0 && from.distance[0] == 0);
  for (std::size_t k = 0; k < heights.size(); ++k)
    CHECK(std::abs(from.distance[k] - heights[k]) <= 1e-15 * (heights[k] + 1) && (from.direction[k] - Point(0, 1)).norm() < 1e-15);
  const auto odd = smoothed_distance({-1e-9, 0, NAN, 0.5}, {RealGradient(1), RealGradient(1), RealGradient(1), RealGradient()}, e);
  CHECK(odd.lost == 3);
  for (const int k : {0, 1, 2})
    CHECK(std::isinf(odd.distance[k]) && odd.direction[k].norm() == 0);
  CHECK(std::abs(odd.distance[3] - e * std::log(2.)) < 1e-16 && odd.direction[3].norm() == 0);
  CHECK(refuses([] { smoothed_distance({1}, {}, 1); }, "do not match"));
  CHECK(refuses([] { smoothed_distance({}, {}, 0); }, "over 0"));
}

void refusals(const Parallel::Communicator & comm)
{
  ReplicatedMesh mesh(comm), line(comm);
  build(mesh, QUAD4, {1, 2, 4, 0}, 4);
  CHECK(refuses([&] { gradient_by_least_squares(mesh, {1, 2}); }, "do not match"));
  CHECK(refuses([&] { gradient_by_elements(mesh, {1, 2}); }, "do not match"));
  // a cell squeezed flat: all of a node's neighbours are on one line, along an axis or slanted; or, in space, in one slanted plane
  MeshTools::Generation::build_square(line, 1, 1, 0, 1, 0, 1, QUAD4);
  for (const double slant : {0., 0.7})
    {
      for (auto * n : line.node_ptr_range())
        {
          const double x = 0.3 + n->id() * 1.1 + n->id() % 2 * 0.17;
          static_cast<Point &>(*n) = Point(x, slant * x);
        }
      CHECK(refuses([&] { gradient_by_least_squares(line, std::vector<Real>(4)); }, "its neighbours do not fix a gradient"));
    }
  ReplicatedMesh sheet(comm);
  MeshTools::Generation::build_cube(sheet, 1, 1, 1, 0, 1, 0, 1, 0, 1, HEX8);
  for (auto * n : sheet.node_ptr_range())
    (*n)(0) += 0.3 * (*n)(2), (*n)(1) += 0.2 * (*n)(2), (*n)(2) = 0.3 * (*n)(0) - 0.7 * (*n)(1);
  CHECK(refuses([&] { gradient_by_least_squares(sheet, std::vector<Real>(8)); }, "its neighbours do not fix a gradient"));
}

} // namespace

int main(int argc, char ** argv)
{
  return run_tests(argc, argv,
                   {{"exact for what they hold", exact_for_what_they_hold},
                    {"mixed cells", mixed_cells},
                    {"the weight", the_weight},
                    {"over a flat wall", over_a_flat_wall},
                    {"the smoothed distance", the_smoothed_distance},
                    {"refusals", refusals}});
}
