// The distance to the wall and the direction from it: each kind of side against a dense sampling of itself, then whole meshes
// against shapes known in closed form. Every mesh is searched by the tree and plainly, and the
// two must agree to the bit (X1). The bars X1 to X4 and X6 are those of docs/SPRINT-b4-wall-distance.md.

#include "check.h"
#include "columns.h"
#include "shapes.h"
#include "smooth.h"
#include "wall_distance.h"

#include "libmesh/boundary_info.h"
#include "libmesh/elem.h"
#include "libmesh/mesh_generation.h"
#include "libmesh/node.h"

#include <cstdio>
#include <map>
#include <random>
#include <set>

using namespace libMesh;
using namespace meshgen;

namespace
{

using Shape = WallSide::Shape;

double largest(const MeshBase & mesh) // the mesh's size
{
  Point low = mesh.point(0), high = low;
  for (const auto * n : mesh.node_ptr_range())
    for (int k = 0; k < 3; ++k)
      low(k) = std::min(low(k), (*n)(k)), high(k) = std::max(high(k), (*n)(k));
  return (high - low).norm();
}

/// The distance and direction by the tree, and by the plain search too, unless that would take long. X1.
FromWall from(const MeshBase & mesh, const std::vector<boundary_id_type> & wall)
{
  const auto found = wall_distance(mesh, wall);
  if (double(wall_sides(mesh, wall).size()) * mesh.n_nodes() < 3e7)
    {
      const auto plain = wall_distance_plain(mesh, wall);
      CHECK(found.distance == plain.distance);
      CHECK(found.direction == plain.direction);
    }
  return found;
}

double degrees(const Point & a, const Point & b) { return std::atan2(a.cross(b).norm(), a * b) * 180 / pi; }

// ---------------------------------------------------------------------------------------------- one side

WallSide side_of(Shape shape, const std::vector<Point> & points)
{
  WallSide s;
  s.shape = shape, s.number = points.size();
  std::copy(points.begin(), points.end(), s.points.begin());
  return s;
}

const Foot & nearest(const std::vector<Foot> & feet)
{
  return *std::min_element(feet.begin(), feet.end(), [](const Foot & a, const Foot & b) { return a.distance < b.distance; });
}

// Sides of every shape at random, some bent or twisted hard, some long and thin, from points far, near and on them. No sampled place is
// nearer than the one found, and the one found is on the side, where its coordinates say.
void against_sampling(const Parallel::Communicator &)
{
  std::mt19937 dice(1);
  std::uniform_real_distribution<double> any(-1, 1);
  const auto point = [&](bool flat) { return Point(any(dice), any(dice), flat ? 0 : any(dice)); };
  for (const auto shape : {Shape::straight_edge, Shape::curved_edge, Shape::triangle, Shape::face})
    {
      double worst = 0, off_side = 0, slant = 0;
      for (int trial = 0; trial < 400; ++trial)
        {
          const bool edge = shape == Shape::straight_edge || shape == Shape::curved_edge, flat = edge && trial % 2;
          std::vector<Point> x;
          for (int k = 0; k < (shape == Shape::straight_edge ? 2 : shape == Shape::face ? 4 : 3); ++k)
            x.push_back(point(flat));
          if (shape == Shape::face && trial % 4) // most are nearly flat and some of these thin; the rest are of four random points
            {
              const double thin = trial % 4 == 1 ? 1e-5 : trial % 4 == 2 ? 1e-2 : 1;
              const Point a = x[0], b = x[1], c = (x[2] - b) * thin;
              x = {a, b, b + c, a + c + point(false) * (0.1 * thin)};
              if (trial % 8 < 4) // thin the other way
                std::rotate(x.begin(), x.begin() + 1, x.end());
            }
          if (shape == Shape::curved_edge && trial % 4 < 2)
            x[2] = (x[0] + x[1]) / 2 + x[2] * 0.05;
          const auto side = side_of(shape, x);
          const auto place = [&](double s, double t) { // s and t from 0 to 1
            return shape == Shape::triangle ? x[0] + ((x[1] - x[0]) + (x[2] - x[1]) * t) * s : side.at(2 * s - 1, 2 * t - 1);
          };
          Point p = point(flat);
          if (trial % 5 == 0)
            p = place((1 + any(dice)) / 2, (1 + any(dice)) / 2) + p * (trial % 2 ? 1e-6 : 0);
          else if (trial % 7 == 0)
            p = x[0];
          std::vector<Foot> feet;
          side.feet(p, feet);
          const auto & found = nearest(feet);
          double least = 1e30;
          const int n = edge ? 4000 : 120, m = edge ? 0 : n;
          for (int i = 0; i <= n; ++i)
            for (int j = 0; j <= m; ++j)
              least = std::min(least, (place(double(i) / n, m ? double(j) / m : 0) - p).norm());
          worst = std::max(worst, found.distance - least);
          CHECK(std::abs(found.from.norm() - found.distance) < 1e-15);
          // the normal, against differences along the side, which are exact for these curves
          if (shape == Shape::face || flat)
            {
              const double s = 0.7 * any(dice), t = 0.7 * any(dice), h = 0.25;
              const Point along = side.at(s + h, t) - side.at(s - h, t), up = side.at(s, t + h) - side.at(s, t - h),
                          out = edge ? Point(along(1), -along(0)) : Point(along.cross(up));
              CHECK((side.normal(s, t) + out.unit()).norm() < 1e-9);
            }
          for (const auto & f : feet)
            {
              CHECK(std::abs(f.u) <= 1 && std::abs(f.v) <= 1);
              // from a place inside a side the point is square to it: how far along the side the place is off that
              if (shape != Shape::triangle && std::abs(f.u) < 0.99 && std::abs(f.v) < 0.99)
                for (const bool other : {false, true})
                  if (const Point t = other ? side.at(f.u, f.v + 0.01) - side.at(f.u, f.v - 0.01) : side.at(f.u + 0.01, f.v) - side.at(f.u - 0.01, f.v);
                      t.norm() > 1e-9)
                    slant = std::max(slant, std::abs(f.from * t) / t.norm());
              if (shape == Shape::triangle)
                {
                  // on the triangle: the three parts it makes there fill it
                  const Point q = p + f.from;
                  const auto part = [&](int a, int b) { return (x[a] - q).cross(x[b] - q).norm(); };
                  off_side = std::max(off_side, std::abs(part(0, 1) + part(1, 2) + part(2, 0) - (x[1] - x[0]).cross(x[2] - x[0]).norm()));
                }
              else
                off_side = std::max(off_side, (side.at(f.u, f.v) - (p + f.from)).norm());
            }
        }
      std::printf("  shape %d: further than a sampled place by at most %.2g, off the side by %.2g, off the square by %.2g\n", int(shape), worst, off_side, slant);
      CHECK(slant < 1e-12);
      CHECK(worst < 1e-14);
      CHECK(off_side < 1e-14);
    }
}

// Two places on one curved edge, equally near: both are given.
void two_feet_on_one_edge(const Parallel::Communicator &)
{
  const auto arc = side_of(Shape::curved_edge, {{-1, 1}, {1, 1}, {0, 0}}); // y = x^2
  std::vector<Foot> feet;
  arc.feet({0, 1}, feet); // the feet are at x^2 = 1/2, at a distance of sqrt(3) / 2
  int near = 0;
  for (const auto & f : feet)
    if (std::abs(f.distance - std::sqrt(0.75)) < 1e-14)
      {
        ++near;
        CHECK(std::abs(f.from(1) + 0.5) < 1e-14 && std::abs(std::abs(f.from(0)) - std::sqrt(0.5)) < 1e-14);
      }
  CHECK(near == 2);
}

// ---------------------------------------------------------------------------------------------- true shapes: X2 and X3

/// A whole ring between the circles of radius 1 and 2, `n` node spacings round it, its columns turned by 0.3 radians on the way out.
void ring(MeshBase & mesh, ElemType type, int n)
{
  std::vector<Point> wall, outer;
  for (int i = 0; i < n; ++i)
    wall.push_back(space(std::polar(1., -2 * pi * i / n))), outer.push_back(wall.back() * 2);
  build_columns(mesh, wall, outer, fractions(16, 0), type, true);
  for (auto * node : mesh.node_ptr_range())
    static_cast<Point &>(*node) = space(plane(*node) * std::polar(1., 0.3 * (node->norm() - 1)));
}

void shell(MeshBase & mesh, int n)
{
  build_shell(mesh, {1, 2, 6}, n);
  for (auto * node : mesh.node_ptr_range())
    {
      const Point p = *node;
      const Complex z = Complex(p(1), p(2)) * std::polar(1., 0.3 * (p.norm() - 1));
      static_cast<Point &>(*node) = Point(p(0), z.real(), z.imag());
    }
}

struct Truth
{
  std::function<double(const Point &)> distance;
  std::function<Point(const Point &)> direction;
  std::function<bool(const Point &)> counts = [](const Point &) { return true; }; ///< whether the wall under the node is in the mesh
  std::function<bool(const Point &)> ends = [](const Point &) { return false; };  ///< whether the wall ends at this node of it
};

struct Off
{
  double distance = 0, sag = 0;  ///< the largest at a node, and of the wall's sides
  double direction = 0, at_wall = 0, at_edge = 0, half = 0; ///< degrees; at the wall's nodes apart, and at those where it ends, whose
                                                           ///< normal is from one side; `half` is half the largest angle between two
                                                           ///< sides that share a node
};

Off off(const MeshBase & mesh, boundary_id_type wall, const Truth & truth)
{
  Off e;
  const auto sides = wall_sides(mesh, {wall});
  const bool edges = sides[0].shape == Shape::straight_edge || sides[0].shape == Shape::curved_edge;
  std::map<dof_id_type, std::vector<Point>> normals;
  for (const auto & s : sides)
    {
      const int n = edges ? 60 : 20;
      for (int i = 0; i <= n; ++i)
        for (int j = 0; j <= (edges ? 0 : n); ++j)
          {
            const Point p = s.shape != Shape::triangle ? s.at(2. * i / n - 1, 2. * j / n - 1)
                                                       : s.points[0] + ((s.points[1] - s.points[0]) * (n - j) + (s.points[2] - s.points[0]) * j) * (double(i) / n / n);
            e.sag = std::max(e.sag, std::abs(truth.distance(p)));
          }
      for (unsigned int k = 0; k < s.number; ++k)
        normals[s.nodes[k]].push_back(s.normal(0, 0));
    }
  for (const auto & [node, all] : normals)
    for (const auto & a : all)
      for (const auto & b : all)
        e.half = std::max(e.half, degrees(a, b) / 2);
  const auto found = from(mesh, {wall});
  double unit = 0;
  for (const auto * n : mesh.node_ptr_range())
    {
      const auto & d = found.direction[n->id()];
      unit = std::max(unit, std::abs(d.norm() - 1));
      if (!truth.counts(*n))
        continue;
      e.distance = std::max(e.distance, std::abs(found.distance[n->id()] - truth.distance(*n)));
      const auto at = normals.find(n->id());
      auto & worst = at == normals.end() ? e.direction : truth.ends(*n) ? e.at_edge : e.at_wall;
      worst = std::max(worst, degrees(d, truth.direction(*n)));
      if (normals.count(n->id()))
        CHECK(found.distance[n->id()] == 0);
    }
  CHECK(unit < 1e-14);
  return e;
}

/// Three refinements: errors, and orders within `band` of 2 for straight sides, of 3 or more for curved ones.
void refine(const char * what, bool curved, const std::vector<int> & numbers, const std::function<Off(int)> & run)
{
  std::vector<Off> all;
  for (const int n : numbers)
    {
      all.push_back(run(n));
      const auto & e = all.back();
      std::printf("  %-34s %4d: distance off %9.3g, sag %9.3g; direction off %8.3g degrees, at the wall %8.3g, at its end %8.3g, half an angle %8.3g", what,
                  n, e.distance, e.sag, e.direction, e.at_wall, e.at_edge, e.half);
      CHECK(e.distance <= e.sag * 1.001 + 1e-14); // the sag is itself of so many places on a side
      CHECK(e.direction <= e.half * (1 + 1e-9));
      CHECK(e.at_wall <= e.half * (1 + 1e-9));
      CHECK(e.at_edge <= 2 * e.half);
      if (all.size() > 1)
        {
          const auto & c = all[all.size() - 2];
          const double found = order(c.distance, e.distance), turn = order(c.direction, e.direction);
          std::printf("; orders %.2f, %.2f", found, turn);
          CHECK(curved ? found >= 3 : std::abs(found - 2) <= 0.2);
        }
      if (curved) // the normal where the wall ends is the curve's there, not the chord's
        CHECK(e.at_edge <= 0.01 * e.half);
      std::printf("\n");
    }
  // The direction's largest error depends on where the nodes fall among the sides, so its order is read over the whole sequence.
  const double turn = order(all.front().direction, all.back().direction) / (all.size() - 1);
  std::printf("    the direction's order over the sequence: %.2f\n", turn);
  CHECK(turn >= 0.8);
}

void circles(const Parallel::Communicator & comm)
{
  const Truth inside{[](const Point & p) { return p.norm() - 1; }, [](const Point & p) { return p.unit(); }},
      outside{[](const Point & p) { return 2 - p.norm(); }, [](const Point & p) { return -p.unit(); }};
  for (const auto type : quads)
    for (const bool out : {false, true})
      refine((std::string(name(type)) + (out ? ", the outer circle" : ", the inner circle")).c_str(), type == QUAD9, {32, 64, 128, 256}, [&](int n) {
        ReplicatedMesh mesh(comm);
        ring(mesh, type, n);
        return off(mesh, out ? outer_side : wall_side, out ? outside : inside);
      });
}

void ellipses(const Parallel::Communicator & comm)
{
  // the foot on x = 2 cos t, y = sin t, from the best of many places and then by Newton
  const auto foot = [](const Point & p) {
    double t = 0, least = 1e30;
    for (int k = 0; k <= 400; ++k)
      if (const double a = pi * k / 400, d = (Point(2 * std::cos(a), std::sin(a)) - p).norm(); d < least)
        least = d, t = a;
    for (int k = 0; k < 30; ++k)
      {
        const double c = std::cos(t), s = std::sin(t), g = -2 * s * (2 * c - p(0)) + c * (s - p(1)),
                     h = 4 * s * s - 2 * c * (2 * c - p(0)) + c * c - s * (s - p(1));
        t -= g / h;
      }
    return t;
  };
  const Truth truth{[&](const Point & p) {
                      const double t = foot(p);
                      return (p - Point(2 * std::cos(t), std::sin(t))).norm();
                    },
                    [&](const Point & p) {
                      const double t = foot(p);
                      return Point(std::cos(t), 2 * std::sin(t)).unit();
                    },
                    [](const Point &) { return true; },
                    [](const Point & p) { return std::abs(p(1)) < 1e-12; }};
  for (const auto type : quads)
    refine((std::string(name(type)) + ", an ellipse").c_str(), type == QUAD9, {48, 96, 192, 384}, [&](int n) {
      ReplicatedMesh mesh(comm);
      half(mesh, Ellipses(), n, 16, type);
      return off(mesh, wall_side, truth);
    });
}

/// The sixth of a sphere that a cube's +x face looks out on.
Truth sphere()
{
  const auto side = [](const Point & p) { return std::max(std::abs(p(1)), std::abs(p(2))) / p(0); };
  return {[](const Point & p) { return p.norm() - 1; }, [](const Point & p) { return p.unit(); },
          [=](const Point & p) { return side(p) <= 1 + 1e-9; }, [=](const Point & p) { return side(p) >= 1 - 1e-9; }};
}

void spheres(const Parallel::Communicator & comm)
{
  refine("HEX8, a sphere", false, {8, 16, 32, 64}, [&](int n) {
    ReplicatedMesh mesh(comm);
    shell(mesh, n);
    return off(mesh, wall_side, sphere());
  });
}

// ---------------------------------------------------------------------------------------------- other cells: X6

/// The same piece of a shell in tetrahedra or prisms, from a cube of them; the wall is side set 0, of triangles.
void shell_of(UnstructuredMesh & mesh, ElemType type, int n)
{
  MeshTools::Generation::build_cube(mesh, n, n, 4, -1, 1, -1, 1, 1, 2, type);
  for (auto * node : mesh.node_ptr_range())
    {
      const Point p = *node;
      const Complex along = Complex(std::tan(pi / 4 * p(0)), std::tan(pi / 4 * p(1)));
      const double size = p(2) / std::sqrt(1 + std::norm(along));
      const Complex turned = along * size * std::polar(1., 0.3 * (p(2) - 1));
      static_cast<Point &>(*node) = Point(size, turned.real(), turned.imag());
    }
}

/// The ring, with its cells cut in two: all of them, or every second one, for a mesh of both kinds.
void ring_of_triangles(MeshBase & mesh, int n, bool all)
{
  ring(mesh, QUAD4, n);
  auto & sets = mesh.get_boundary_info();
  std::vector<Elem *> cells;
  for (auto * e : mesh.element_ptr_range())
    if (all || e->id() % 2)
      cells.push_back(e);
  for (auto * e : cells)
    {
      std::vector<Node *> x;
      for (auto & node : e->node_ref_range())
        x.push_back(&node);
      auto * low = mesh.add_elem(Elem::build(TRI3)), * high = mesh.add_elem(Elem::build(TRI3));
      for (int k = 0; k < 3; ++k)
        low->set_node(k, x[k]), high->set_node(k, x[(k + 2) % 4]); // 0 1 2 and 2 3 0
      if (sets.has_boundary_id(e, 0, wall_side))
        sets.add_side(low, 0, wall_side);
      if (sets.has_boundary_id(e, 2, outer_side))
        sets.add_side(high, 0, outer_side);
      mesh.delete_elem(e);
    }
}

void other_cells(const Parallel::Communicator & comm)
{
  const Truth circle{[](const Point & p) { return p.norm() - 1; }, [](const Point & p) { return p.unit(); }};
  for (const bool all : {true, false})
    refine(all ? "TRI3, a circle" : "TRI3 and QUAD4, a circle", false, {32, 64, 128, 256}, [&](int n) {
      ReplicatedMesh mesh(comm);
      ring_of_triangles(mesh, n, all);
      return off(mesh, wall_side, circle);
    });
  for (const auto type : {TET4, PRISM6})
    refine(type == TET4 ? "TET4, a sphere" : "PRISM6, a sphere", false, type == TET4 ? std::vector<int>{8, 16, 32, 64} : std::vector<int>{16, 32, 64, 128}, [&](int n) {
      ReplicatedMesh mesh(comm);
      shell_of(mesh, type, n);
      return off(mesh, 0, sphere());
    });
}

// Walls whose nodes are moved at random by up to 0.4 of a spacing, a curved edge's middle too, so that sides cross, fold and bulge past their nodes.
// The cells are no longer sound, and there is no true shape: only that the tree and the plain search agree (X1).
void a_ragged_wall(const Parallel::Communicator & comm)
{
  std::mt19937 dice(2);
  std::uniform_real_distribution<double> any(-1, 1);
  for (const auto type : {QUAD4, QUAD9, HEX8, TET4})
    for (int trial = 0; trial < 10; ++trial)
      {
        ReplicatedMesh mesh(comm);
        const bool solid = type == HEX8 || type == TET4;
        type == TET4 ? shell_of(mesh, type, 8) : type == HEX8 ? shell(mesh, 8) : ring(mesh, type, 32);
        const boundary_id_type wall = type == TET4 ? 0 : wall_side;
        std::set<dof_id_type> on;
        for (const auto & s : wall_sides(mesh, {wall}))
          on.insert(s.nodes.begin(), s.nodes.begin() + s.number);
        for (const auto n : on)
          static_cast<Point &>(mesh.node_ref(n)) += Point(any(dice), any(dice), solid ? any(dice) : 0) * (0.4 * (solid ? 0.2 : 2 * pi / 32));
        from(mesh, {wall});
      }
}

// A cube with three of its faces as the wall, in tetrahedra and in prisms: min(x, y, z). The normal at a node where two of the faces meet is
// the average over the sides that meet there, and one face may bring more triangles than the other: how far that leans is printed.
void a_box_of_other_cells(const Parallel::Communicator & comm)
{
  for (const auto type : {HEX8, PRISM6, TET4})
    {
      ReplicatedMesh mesh(comm);
      MeshTools::Generation::build_cube(mesh, 6, 6, 6, 0, 1, 0, 1, 0, 1, type);
      const auto found = from(mesh, {4, 1, 0});
      double distance = 0, direction = 0, lean = 0;
      for (const auto * n : mesh.node_ptr_range())
        {
          const double least = std::min({(*n)(0), (*n)(1), (*n)(2)});
          Point want;
          for (int k = 0; k < 3; ++k)
            want(k) = (*n)(k) <= least + 1e-12;
          distance = std::max(distance, std::abs(found.distance[n->id()] - least));
          auto & worst = least == 0 ? lean : direction;
          worst = std::max(worst, degrees(found.direction[n->id()], want));
        }
      std::printf("  %s: the normal on the wall's edges leans by at most %.3g degrees\n", type == HEX8 ? "HEX8" : type == PRISM6 ? "PRISM6" : "TET4", lean);
      CHECK(distance < 1e-15);
      CHECK(direction < 1e-12);
    }
}

// ---------------------------------------------------------------------------------------------- ties

// A wall that turns by 40 degrees towards the fluid, with cells of other lengths on its two sides, so that at some of the nodes above the
// corner the foot is a node of one side and inside a cell's edge on the other. The corner's own column is the bisector.
void a_compression_corner(const Parallel::Communicator & comm)
{
  const double turn = 40 * pi / 180;
  const Complex up = std::polar(1., turn), half = std::polar(1., (pi + turn) / 2);
  const double tall = 1 / std::cos((pi - turn) / 2); // so that the feet of the corner's column are 1/8, 2/8 ... from the corner
  for (const auto type : quads)
    {
      std::vector<Point> wall, outer;
      for (int i = 0; i <= 16; ++i)
        {
          const double r = i < 8 ? (8 - i) * 0.5 : (i - 8) * 0.37;
          wall.push_back(space(i < 8 ? Complex(-r) : up * r));
          outer.push_back(space(half * tall + (i < 8 ? Complex(-r) : up * r)));
        }
      ReplicatedMesh mesh(comm);
      const auto columns = build_columns(mesh, wall, outer, fractions(8, 0), type);
      const auto found = from(mesh, {wall_side});
      double turned = 0, distance = 0, nearest_wall = 0;
      for (unsigned int j = 0; j < columns.up; ++j)
        {
          const auto n = columns.node(8, j);
          turned = std::max(turned, degrees(found.direction[n], space(half)));
          distance = std::max(distance, std::abs(found.distance[n] - mesh.point(n).norm() * std::sin((pi - turn) / 2)));
        }
      // and off the bisector, over the walls' lengths, the nearer wall's normal
      for (const auto * node : mesh.node_ptr_range())
        {
          const Complex z = plane(*node), w = z / up;
          if (z.real() < -3.9 || w.real() > 2.8 || std::abs((z / half).imag()) < 1e-9)
            continue;
          const bool first = z.imag() < w.imag();
          nearest_wall = std::max(nearest_wall, degrees(found.direction[node->id()], space(first ? Complex(0, 1) : up * Complex(0, 1))));
        }
      std::printf("  %s: off the bisector by %.2g degrees, off the nearer wall's normal by %.2g\n", name(type), turned, nearest_wall);
      CHECK(turned < 1e-6);
      CHECK(nearest_wall < 1e-6);
      CHECK(distance < 1e-14);
    }
}

// A box of uneven cells with three of its faces as the wall: min(x, y, z), and the average of the axes that tie.
void a_box(const Parallel::Communicator & comm)
{
  ReplicatedMesh mesh(comm);
  MeshTools::Generation::build_cube(mesh, 6, 6, 6, 0, 1, 0, 1, 0, 1, HEX8);
  for (auto * n : mesh.node_ptr_range())
    for (int k = 0; k < 3; ++k)
      (*n)(k) = (*n)(k) * (1 + (*n)(k)) / 2;
  const std::vector<boundary_id_type> walls{4, 1, 0}; // x = 0, y = 0, z = 0
  const auto found = from(mesh, walls);
  double distance = 0, direction = 0;
  for (const auto * n : mesh.node_ptr_range())
    {
      const double least = std::min({(*n)(0), (*n)(1), (*n)(2)});
      Point want;
      for (int k = 0; k < 3; ++k)
        want(k) = (*n)(k) <= least + 1e-12;
      distance = std::max(distance, std::abs(found.distance[n->id()] - least));
      direction = std::max(direction, (found.direction[n->id()] - want.unit()).norm());
    }
  CHECK(distance < 1e-15);
  CHECK(direction < 1e-14);
}

// Midway between two flat walls the directions cancel, and the lowest-numbered side's is taken.
void directions_that_cancel(const Parallel::Communicator & comm)
{
  ReplicatedMesh mesh(comm);
  MeshTools::Generation::build_square(mesh, 3, 4, 0, 1, 0, 1, QUAD4); // cells are numbered from y = 0
  const auto found = from(mesh, {0, 2});
  for (const auto * n : mesh.node_ptr_range())
    {
      CHECK(std::abs(found.distance[n->id()] - std::min((*n)(1), 1 - (*n)(1))) < 1e-15);
      CHECK((found.direction[n->id()] - Point(0, (*n)(1) <= 0.5 + 1e-12 ? 1 : -1)).norm() < 1e-14);
    }
}

// A plate of no thickness, whose nodes are double: those of the upper side look up, those of the lower side down.
void a_thin_plate(const Parallel::Communicator & comm)
{
  ReplicatedMesh mesh(comm);
  for (const double low : {0., -1.})
    {
      const auto first = mesh.n_nodes(), cells = mesh.n_elem();
      for (int k = 0; k < 9; ++k)
        mesh.add_point(Point(k % 3, low + (k / 3) * 0.5), first + k);
      for (int k = 0; k < 4; ++k)
        {
          auto * e = mesh.add_elem(Elem::build_with_id(QUAD4, cells + k));
          const int at = k % 2 + k / 2 * 3, order[] = {0, 1, 4, 3};
          for (int c = 0; c < 4; ++c)
            e->set_node(c, mesh.node_ptr(first + at + order[c]));
          if (k / 2 == (low < 0))
            mesh.get_boundary_info().add_side(e, low < 0 ? 2 : 0, 1);
        }
    }
  const auto found = from(mesh, {1});
  for (const auto * n : mesh.node_ptr_range())
    {
      CHECK(found.distance[n->id()] == std::abs((*n)(1)));
      CHECK((found.direction[n->id()] - Point(0, n->id() < 9 ? 1 : -1)).norm() < 1e-15);
    }
}

// ---------------------------------------------------------------------------------------------- X4

void walls_together(const Parallel::Communicator & comm)
{
  for (const auto type : cell_types)
    {
      ReplicatedMesh mesh(comm);
      type == HEX8 ? shell(mesh, 6) : ring(mesh, type, 24);
      const auto in = from(mesh, {wall_side}), out = from(mesh, {outer_side}),
                 both = from(mesh, {wall_side, outer_side}), again = from(mesh, {outer_side, wall_side, outer_side});
      for (std::size_t n = 0; n < both.distance.size(); ++n)
        {
          CHECK(both.distance[n] == std::min(in.distance[n], out.distance[n]));
          if (std::abs(in.distance[n] - out.distance[n]) > 1e-9)
            CHECK(both.direction[n] == (in.distance[n] < out.distance[n] ? in : out).direction[n]);
        }
      CHECK(again.distance == both.distance && again.direction == both.direction);
      // the wall's sides dealt out to three sets
      auto & sets = mesh.get_boundary_info();
      int k = 0;
      for (const auto & [cell, side, set] : sets.build_side_list())
        if (set == wall_side && ++k % 3)
          sets.remove_side(mesh.elem_ptr(cell), side, set), sets.add_side(mesh.elem_ptr(cell), side, 20 + k % 3);
      const auto dealt = from(mesh, {21, wall_side, 22});
      CHECK(dealt.distance == in.distance && dealt.direction == in.direction);
      CHECK(from(mesh, {21, wall_side}).distance != in.distance);
      // a side in two of the sets is one side
      for (const auto & [cell, side, set] : sets.build_side_list())
        if (set == 21)
          sets.add_side(mesh.elem_ptr(cell), side, 22);
      const auto twice = from(mesh, {21, wall_side, 22});
      CHECK(twice.distance == in.distance && twice.direction == in.direction);
      CHECK(refuses([&] { from(mesh, {wall_side, 99}); }, "no side set 99"));
      CHECK(refuses([&] { from(mesh, {}); }, "at least one side set"));
    }
  ReplicatedMesh higher(comm);
  MeshTools::Generation::build_cube(higher, 1, 1, 1, 0, 1, 0, 1, 0, 1, HEX27);
  CHECK(refuses([&] { from(higher, {0}); }, "is a QUAD9, which has no wall distance"));
}

// The same mesh turned and shifted, or mirrored, has the same distances, and its directions turned or mirrored.
void moved(const Parallel::Communicator & comm)
{
  const Point axis = Point(1, 2, 3).unit();
  const double c = std::cos(0.7), s = std::sin(0.7);
  for (const auto type : cell_types)
    for (const bool mirror : {false, true})
      {
        const auto turn = [&](const Point & p) -> Point {
          if (mirror)
            return Point(-p(0), p(1), p(2));
          const Point a = type == HEX8 ? axis : Point(0, 0, 1);
          return p * c + a.cross(p) * s + a * ((a * p) * (1 - c));
        };
        const Point shift = mirror ? Point() : Point(5, -3, type == HEX8 ? 2 : 0);
        ReplicatedMesh a(comm), b(comm);
        for (auto * m : {&a, &b})
          type == HEX8 ? shell(*m, 6) : ring(*m, type, 24);
        for (auto * n : b.node_ptr_range())
          static_cast<Point &>(*n) = turn(*n) + shift;
        if (mirror) // a mirrored cell is turned over: its nodes are put in the mirrored order, and its sides found again
          {
            const std::vector<unsigned int> order = type == HEX8    ? std::vector<unsigned int>{1, 0, 3, 2, 5, 4, 7, 6}
                                                    : type == QUAD9 ? std::vector<unsigned int>{1, 0, 3, 2, 4, 7, 6, 5, 8}
                                                                    : std::vector<unsigned int>{1, 0, 3, 2};
            for (auto * e : b.element_ptr_range())
              {
                std::vector<Node *> old;
                for (auto & node : e->node_ref_range())
                  old.push_back(&node);
                for (unsigned int k = 0; k < old.size(); ++k)
                  e->set_node(k, old[order[k]]);
              }
          } // the wall is side 0 of its cells before and after
        const auto da = from(a, {wall_side}), db = from(b, {wall_side});
        double distance = 0, direction = 0;
        for (std::size_t n = 0; n < da.distance.size(); ++n)
          {
            distance = std::max(distance, std::abs(da.distance[n] - db.distance[n]));
            direction = std::max(direction, (turn(da.direction[n]) - db.direction[n]).norm());
          }
        CHECK(distance < 1e-12 * largest(a));
        CHECK(direction < 1e-9);
      }
}

// ---------------------------------------------------------------------------------------------- along the columns

// The way along a column against the sum of its pieces, worked out from the shape: on columns turned by 0.3 radians on the way out each node is at
// a known place over its foot. It is never shorter than the distance, and the numbering of the nodes and the cells does not matter.
void along_columns(const Parallel::Communicator & comm)
{
  for (const auto type : {QUAD4, HEX8})
    {
      ReplicatedMesh mesh(comm);
      type == HEX8 ? shell(mesh, 6) : ring(mesh, type, 24);
      const auto on = on_columns(mesh, {wall_side});
      const auto found = from(mesh, {wall_side});
      const unsigned int layers = type == HEX8 ? 6 : 16;
      double off = 0, shorter = 0, longer = 0;
      std::map<dof_id_type, std::set<unsigned int>> columns;
      for (const auto * n : mesh.node_ptr_range())
        {
          const auto & c = on[n->id()];
          CHECK(c.foot != DofObject::invalid_id && c.layer == std::lround((n->norm() - 1) * layers));
          const Point foot = mesh.point(c.foot);
          const auto place = [&](unsigned int j) { // by turning the foot, about x for the shell and z for the ring
            const double r = 1 + double(j) / layers, turn = 0.3 * (r - 1);
            const unsigned int p = type == HEX8 ? 1 : 0, q = p + 1;
            Point x = foot * r;
            x(p) = r * (foot(p) * std::cos(turn) - foot(q) * std::sin(turn)), x(q) = r * (foot(p) * std::sin(turn) + foot(q) * std::cos(turn));
            return x;
          };
          double length = 0;
          for (unsigned int j = 1; j <= c.layer; ++j)
            length += (place(j) - place(j - 1)).norm();
          off = std::max(off, std::max(std::abs(c.length - length), (place(c.layer) - *n).norm()));
          shorter = std::max(shorter, found.distance[n->id()] - c.length), longer = std::max(longer, c.length - found.distance[n->id()]);
          columns[c.foot].insert(c.layer);
        }
      std::printf("  %s: off by %.2g; longer than the distance by up to %.3g\n", type == HEX8 ? "HEX8" : "QUAD4", off, longer);
      CHECK(off < 1e-14 && shorter < 1e-14 && longer > 0.05);
      CHECK(columns.size() == (type == HEX8 ? 49 : 24));
      for (const auto & [foot, some] : columns)
        CHECK(some.size() == layers + 1);
      CHECK(refuses([&] { on_columns(mesh, {wall_side, outer_side}); }, "two columns from the wall meet here"));
    }
  ReplicatedMesh part(comm), curved(comm);
  build_annulus(part, {1, 2, 4, 0}, 8, QUAD4);
  part.get_boundary_info().remove_side(part.elem_ptr(0), 0); // a wall that begins one cell on: its first column has no foot
  std::size_t none = 0;
  for (const auto & c : on_columns(part, {wall_side}))
    none += c.foot == DofObject::invalid_id;
  CHECK(none == 5);
  build_annulus(curved, {1, 2, 4, 0}, 8, QUAD9);
  CHECK(refuses([&] { on_columns(curved, {wall_side}); }, "through QUAD4 and HEX8 only"));
}

} // namespace

int main(int argc, char ** argv)
{
  return run_tests(argc, argv,
                   {{"a side against a sampling of it", against_sampling},
                    {"two feet on one edge", two_feet_on_one_edge},
                    {"circles", circles},
                    {"ellipses", ellipses},
                    {"spheres", spheres},
                    {"other cells", other_cells},
                    {"a box of other cells", a_box_of_other_cells},
                    {"a ragged wall", a_ragged_wall},
                    {"a compression corner", a_compression_corner},
                    {"a box", a_box},
                    {"directions that cancel", directions_that_cancel},
                    {"a thin plate", a_thin_plate},
                    {"walls together", walls_together},
                    {"moved", moved},
                    {"along the columns", along_columns}});
}
