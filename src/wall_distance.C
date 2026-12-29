#include "wall_distance.h"

#include "libmesh/boundary_info.h"
#include "libmesh/elem.h"
#include "libmesh/enum_elem_type.h"
#include "libmesh/enum_to_string.h"
#include "libmesh/mesh_base.h"
#include "libmesh/node.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>

namespace meshgen
{

using libMesh::dof_id_type;
using libMesh::Point;
using libMesh::Real;

namespace
{

// ------------------------------------------------------------------------------------------------ polynomials, lowest power first

template <std::size_t N>
using Poly = std::array<Real, N>;

template <std::size_t N, std::size_t M>
Poly<N + M - 1> operator*(const Poly<N> & a, const Poly<M> & b)
{
  Poly<N + M - 1> c{};
  for (std::size_t i = 0; i < N; ++i)
    for (std::size_t j = 0; j < M; ++j)
      c[i + j] += a[i] * b[j];
  return c;
}

template <std::size_t N>
Real value(const Poly<N> & a, Real x)
{
  Real y = a[N - 1];
  for (std::size_t i = N - 1; i-- > 0;)
    y = y * x + a[i];
  return y;
}

template <std::size_t N>
Poly<N - 1> slope(const Poly<N> & a)
{
  Poly<N - 1> d;
  for (std::size_t i = 1; i < N; ++i)
    d[i - 1] = i * a[i];
  return d;
}

template <std::size_t N>
struct Places
{
  std::array<Real, N> at;
  unsigned int number = 0;
  void add(Real x) { at[number++] = x; }
};

/// The places in (-1, 1) where `a` changes sign. Between the roots of its slope it only rises or only falls, so each such stretch has
/// one or none.
template <std::size_t N>
Places<N> roots(const Poly<N> & a)
{
  Places<N> found;
  if constexpr (N == 2)
    {
      const Real x = -a[0] / a[1];
      if (std::abs(x) < 1) // not so for a constant
        found.add(x);
    }
  else
    {
      const auto d = slope(a);
      const auto turns = roots(d);
      Real low = -1, at_low = value(a, low);
      for (unsigned int k = 0; k <= turns.number; ++k)
        {
          const Real high = k < turns.number ? turns.at[k] : 1, at_high = value(a, high);
          if ((at_low < 0) != (at_high < 0))
            {
              // Newton's steps, and a halving where one would leave the stretch or gains too little
              Real l = low, h = high, x = (l + h) / 2, before = h - l;
              for (int step = 0; step < 100 && h - l > 0; ++step)
                {
                  const Real y = value(a, x);
                  if (y == 0)
                    break;
                  ((y < 0) == (at_low < 0) ? l : h) = x;
                  Real next = x - y / value(d, x);
                  if (!(next > l && next < h) || std::abs(next - x) > before / 2)
                    next = (l + h) / 2;
                  before = std::abs(next - x);
                  x = next;
                  if (before <= std::numeric_limits<Real>::epsilon())
                    break;
                }
              found.add(x);
            }
          low = high, at_low = at_high;
        }
    }
  return found;
}

// ------------------------------------------------------------------------------------------------ the feet, about the point asked about

void add(std::vector<Foot> & feet, const Point & from, Real u, Real v = 0) { feet.push_back({from, u, v, from.norm()}); }

/// The place from 0 to 1 nearest to the origin between a and b, and the point there: the ends' own at the ends.
std::pair<Real, Point> between(const Point & a, const Point & b)
{
  const Point along = b - a;
  const Real t = -(a * along), all = along * along;
  if (!(t > 0))
    return {0, a};
  if (t >= all)
    return {1, b};
  return {t / all, a + along * (t / all)};
}

void on_curved_edge(const Point & a, const Point & b, const Point & middle, std::vector<Foot> & feet)
{
  // middle + s along + s^2 bend
  const Point along = (b - a) / 2, bend = (a + b) / 2 - middle;
  add(feet, a, -1);
  add(feet, b, 1);
  const Poly<4> slope{middle * along, along * along + 2 * (middle * bend), 3 * (along * bend), 2 * (bend * bend)};
  const auto found = roots(slope);
  for (unsigned int k = 0; k < found.number; ++k)
    {
      const Real s = found.at[k];
      add(feet, middle + (along + bend * s) * s, s);
    }
}

void on_triangle(const Point & a, const Point & b, const Point & c, std::vector<Foot> & feet)
{
  // inside, if the origin is over it; else on an edge
  const Point ab = b - a, ac = c - a, n = ab.cross(ac);
  const Real all = n * n, v = -(a.cross(ac) * n), w = -(ab.cross(a) * n);
  if (all > 0 && v > 0 && w > 0 && v + w < all)
    return add(feet, n * ((a * n) / all), 0);
  for (const auto & [p, q] : {std::pair(a, b), {b, c}, {c, a}})
    add(feet, between(p, q).second, 0);
}

void on_face(const std::array<Point, 4> & x, std::vector<Foot> & feet)
{
  // the edges
  for (unsigned int k = 0; k < 4; ++k)
    {
      const auto [t, at] = between(x[k], x[(k + 1) % 4]);
      const Real s = 2 * t - 1;
      k == 0 ? add(feet, at, s, -1) : k == 1 ? add(feet, at, 1, s) : k == 2 ? add(feet, at, -s, 1) : add(feet, at, -1, -s);
    }
  // Inside: the face is A(v) + u B(v), a straight line for each v. The nearest place on the line is u = -A.B / B.B, and the
  // square of its distance A.A - (A.B)^2 / B.B; the slope of that by v, times (B.B)^2, is the polynomial.
  const Point a0 = (x[0] + x[1] + x[2] + x[3]) / 4, a1 = (x[2] + x[3] - x[0] - x[1]) / 4, b0 = (x[1] + x[2] - x[0] - x[3]) / 4,
              b1 = (x[0] + x[2] - x[1] - x[3]) / 4;
  const Poly<3> aa{a0 * a0, 2 * (a0 * a1), a1 * a1}, ab{a0 * b0, a0 * b1 + a1 * b0, a1 * b1}, bb{b0 * b0, 2 * (b0 * b1), b1 * b1};
  const auto first = slope(aa) * (bb * bb), second = ab * (slope(ab) * bb), third = ab * (ab * slope(bb));
  Poly<6> by_v;
  for (unsigned int k = 0; k < 6; ++k)
    by_v[k] = first[k] - 2 * second[k] + third[k];
  const auto found = roots(by_v);
  for (unsigned int k = 0; k < found.number; ++k)
    {
      const Real v = found.at[k], u = -value(ab, v) / value(bb, v);
      if (std::abs(u) < 1)
        add(feet, a0 + a1 * v + (b0 + b1 * v) * u, u, v);
    }
}

/// The side's own coordinates of its node k.
std::pair<Real, Real> corner(WallSide::Shape shape, unsigned int k)
{
  if (shape == WallSide::Shape::face)
    return {k == 1 || k == 2 ? 1 : -1, k >= 2 ? 1 : -1};
  return {k == 0 ? -1 : k == 1 ? 1 : 0, 0};
}

/// The average of unit vectors, made one; the first of them if they cancel.
Point average(const std::vector<Point> & all)
{
  Point sum;
  for (const auto & one : all)
    sum += one;
  if (all.empty() || sum.norm() > 1e-6 * all.size())
    return all.empty() ? sum : Point(sum.unit());
  return all.front();
}

/// The search's result at a node of no wall side: of the feet found, with their sides' numbers, those as near as the least but for
/// `tol` are kept, and put together by the rules at the top of wall_distance.h.
std::pair<Real, Point> settle(const std::vector<WallSide> & sides, std::vector<std::pair<std::size_t, Foot>> & near, Real tol)
{
  Real least = std::numeric_limits<Real>::infinity();
  for (const auto & [side, foot] : near)
    least = std::min(least, foot.distance);
  std::erase_if(near, [&](const auto & n) { return n.second.distance > least + tol; });

  std::vector<Point> directions;
  if (least <= tol) // on the wall, and not one of its nodes
    {
      std::size_t last = sides.size();
      std::sort(near.begin(), near.end(), [](const auto & a, const auto & b) {
        return std::tuple(a.first, a.second.u, a.second.v) < std::tuple(b.first, b.second.u, b.second.v);
      });
      for (const auto & [side, foot] : near)
        if (side != last)
          directions.push_back(sides[last = side].normal(foot.u, foot.v));
      return {least, average(directions)};
    }

  // The nearest first, so that it stands for those that are the same point as it. A distance d grows by e^2 / 2d at e from the
  // least: feet nearer to one another than such an e for `tol` can not be told apart by their distance.
  // All that tells two feet apart is in the order, so that it does not matter in which order they were found.
  std::sort(near.begin(), near.end(), [](const auto & a, const auto & b) {
    return std::tuple(a.second.distance, a.first, a.second.u, a.second.v) < std::tuple(b.second.distance, b.first, b.second.u, b.second.v);
  });
  const Real same = 4 * std::sqrt(2 * least * tol);
  std::vector<std::pair<std::size_t, Foot>> apart;
  for (const auto & n : near)
    {
      const auto as = std::find_if(apart.begin(), apart.end(), [&](const auto & m) { return (m.second.from - n.second.from).norm() <= same; });
      if (as == apart.end())
        apart.push_back(n);
      else
        as->first = std::min(as->first, n.first);
    }
  std::stable_sort(apart.begin(), apart.end(), [](const auto & a, const auto & b) { return a.first < b.first; });
  for (const auto & [side, foot] : apart)
    directions.push_back(-foot.from / foot.distance);
  return {least, average(directions)};
}

// ------------------------------------------------------------------------------------------------ the search

struct Range
{
  Point low, high;

  static Range none()
  {
    constexpr Real far = std::numeric_limits<Real>::infinity();
    return {Point(far, far, far), Point(-far, -far, -far)};
  }
  void hold(const Point & p)
  {
    for (unsigned int k = 0; k < 3; ++k)
      low(k) = std::min(low(k), p(k)), high(k) = std::max(high(k), p(k));
  }
};

/// A box turned to face as the piece of wall in it does. So it is as thick as the piece bulges, which falls as the square of the piece's
/// length. One along the axes is as thick as a slanted piece is long, and the finer the mesh the more of those are too near to pass over.
struct Box
{
  std::array<Point, 3> way; ///< unit vectors, square to one another
  Range range = Range::none(); ///< along them

  /// its first way along `facing`, or along x if that is nothing
  explicit Box(const Point & facing)
  {
    const Real size = facing.norm();
    way[0] = size > 0 ? Point(facing / size) : Point(1, 0, 0);
    unsigned int k = 0; // the axis furthest from it
    for (const unsigned int other : {1u, 2u})
      if (std::abs(way[0](other)) < std::abs(way[0](k)))
        k = other;
    Point axis;
    axis(k) = 1;
    way[1] = way[0].cross(axis).unit();
    way[2] = way[0].cross(way[1]);
  }
  Point turned(const Point & p) const { return {way[0] * p, way[1] * p, way[2] * p}; }
  Real distance(const Point & p) const
  {
    const Point q = turned(p);
    Real sum = 0;
    for (unsigned int k = 0; k < 3; ++k)
      {
        const Real d = std::max({range.low(k) - q(k), q(k) - range.high(k), Real(0)});
        sum += d * d;
      }
    return std::sqrt(sum);
  }
};

/// Points whose hull holds the side: its nodes, but for a curved edge its ends and where its end tangents meet.
std::array<Point, 4> hull(const WallSide & side)
{
  auto points = side.points;
  if (side.shape == WallSide::Shape::curved_edge)
    points[2] = side.points[2] * 2 - (side.points[0] + side.points[1]) / 2;
  return points;
}

/// Boxes in boxes: each is parted across its longest way, half of its sides to each part, until few are left.
class Tree
{
public:
  explicit Tree(const std::vector<WallSide> & sides)
  {
    for (std::size_t s = 0; s < sides.size(); ++s)
      order.push_back(s);
    part(sides, 0, sides.size());
  }

  /// Call look(side) for every side that may be within reach() of p, the nearer boxes first; reach() may fall as sides are looked at.
  template <class Reach, class Look>
  void operator()(const Point & p, const Reach & reach, const Look & look) const
  {
    std::array<std::pair<Real, std::size_t>, 128> waiting; // the parts are halves, so the tree is never as deep as this
    std::size_t n = 0;
    waiting[n++] = {branches[0].box.distance(p), 0};
    while (n > 0)
      {
        const auto [off, at] = waiting[--n];
        if (off > reach())
          continue;
        const auto & branch = branches[at];
        if (branch.other == 0)
          {
            for (std::size_t k = branch.first; k < branch.last; ++k)
              look(order[k]);
            continue;
          }
        std::pair<Real, std::size_t> a{branches[at + 1].box.distance(p), at + 1}, b{branches[branch.other].box.distance(p), branch.other};
        if (a.first < b.first)
          std::swap(a, b);
        waiting[n++] = a, waiting[n++] = b;
      }
  }

private:
  struct Branch
  {
    Box box;
    std::size_t first, last; ///< its sides, in `order`
    std::size_t other = 0;   ///< its second part; the first is next to it. 0: it has none
  };
  std::vector<Branch> branches;
  std::vector<std::size_t> order;

  void part(const std::vector<WallSide> & sides, std::size_t first, std::size_t last)
  {
    const std::size_t at = branches.size();
    Point facing;
    for (std::size_t k = first; k < last; ++k)
      facing += sides[order[k]].normal(0, 0);
    Box box(facing);
    Range middles = Range::none();
    const auto middle = [&](std::size_t s) {
      Point sum;
      for (unsigned int k = 0; k < sides[s].number; ++k)
        sum += sides[s].points[k];
      return box.turned(sum / sides[s].number);
    };
    for (std::size_t k = first; k < last; ++k)
      {
        const auto points = hull(sides[order[k]]);
        for (unsigned int c = 0; c < sides[order[k]].number; ++c)
          box.range.hold(box.turned(points[c]));
        middles.hold(middle(order[k]));
      }
    branches.push_back({box, first, last});
    if (last - first <= 4)
      return;
    const Point size = middles.high - middles.low;
    const unsigned int way = size(0) >= size(1) && size(0) >= size(2) ? 0 : size(1) >= size(2) ? 1 : 2;
    const std::size_t half = (first + last) / 2;
    std::nth_element(order.begin() + first, order.begin() + half, order.begin() + last,
                     [&](std::size_t a, std::size_t b) { return std::pair(middle(a)(way), a) < std::pair(middle(b)(way), b); });
    part(sides, first, half);
    branches[at].other = branches.size();
    part(sides, half, last);
  }
};

/// The distance and direction at every node, from the sides that `search` offers: search(p, reach, look), as the tree's.
template <class Search>
FromWall from_wall(const libMesh::MeshBase & mesh, const std::vector<WallSide> & sides, const Search & search)
{
  FromWall out{std::vector<Real>(mesh.max_node_id()), std::vector<Point>(mesh.max_node_id())};
  Range all = Range::none();
  for (const auto * node : mesh.node_ptr_range())
    all.hold(*node);
  const Real tol = 1e-12 * (all.high - all.low).norm();
  std::vector<std::vector<Point>> normals(mesh.max_node_id()); // at the wall's own nodes
  for (const auto & side : sides)
    for (unsigned int k = 0; k < side.number; ++k)
      {
        const auto [u, v] = corner(side.shape, k);
        if (const Point n = side.normal(u, v); n.norm_sq() > 0)
          normals[side.nodes[k]].push_back(n);
      }

  std::vector<Foot> feet;
  std::vector<std::pair<std::size_t, Foot>> near;
  for (const auto * node : mesh.node_ptr_range())
    {
      const auto n = node->id();
      if (!normals[n].empty())
        {
          out.direction[n] = average(normals[n]);
          continue;
        }
      near.clear();
      Real least = std::numeric_limits<Real>::infinity();
      search(
          *node, [&] { return least + 2 * tol; }, // twice, for the round-off in a box's distance
          [&](std::size_t s) {
            feet.clear();
            sides[s].feet(*node, feet);
            for (const auto & foot : feet)
              if (foot.distance <= least + tol)
                {
                  near.emplace_back(s, foot);
                  least = std::min(least, foot.distance);
                }
          });
      std::tie(out.distance[n], out.direction[n]) = settle(sides, near, tol);
    }
  return out;
}

} // namespace

void WallSide::feet(const Point & p, std::vector<Foot> & feet) const
{
  std::array<Point, 4> x;
  for (unsigned int k = 0; k < number; ++k)
    x[k] = points[k] - p;
  switch (shape)
    {
    case Shape::straight_edge:
      {
        const auto [t, at] = between(x[0], x[1]);
        return add(feet, at, 2 * t - 1);
      }
    case Shape::curved_edge:
      return on_curved_edge(x[0], x[1], x[2], feet);
    case Shape::triangle:
      return on_triangle(x[0], x[1], x[2], feet);
    case Shape::face:
      return on_face(x, feet);
    }
}

Point WallSide::at(Real u, Real v) const
{
  if (shape == Shape::face)
    return (points[0] * ((1 - u) * (1 - v)) + points[1] * ((1 + u) * (1 - v)) + points[2] * ((1 + u) * (1 + v)) +
            points[3] * ((1 - u) * (1 + v))) / 4;
  if (shape == Shape::triangle)
    throw std::invalid_argument("a triangle's places have no coordinates");
  const Point straight = (points[0] * (1 - u) + points[1] * (1 + u)) / 2;
  if (shape == Shape::straight_edge)
    return straight;
  return straight + (points[2] - (points[0] + points[1]) / 2) * (1 - u * u);
}

Point WallSide::normal(Real u, Real v) const
{
  // libMesh orders a side's nodes so that these are out of the cell with the sign changed
  Point n;
  if (shape == Shape::triangle)
    n = (points[2] - points[0]).cross(points[1] - points[0]);
  else if (shape == Shape::face)
    n = ((points[3] - points[0]) * (1 - u) + (points[2] - points[1]) * (1 + u))
            .cross((points[1] - points[0]) * (1 - v) + (points[2] - points[3]) * (1 + v));
  else
    {
      Point along = points[1] - points[0];
      if (shape == Shape::curved_edge)
        along -= (points[2] - (points[0] + points[1]) / 2) * (4 * u);
      n = Point(-along(1), along(0));
    }
  const Real size = n.norm();
  return size > 0 ? n / size : Point();
}

std::vector<WallSide> wall_sides(const libMesh::MeshBase & mesh, const std::vector<libMesh::boundary_id_type> & wall)
{
  if (!mesh.is_serial())
    throw std::runtime_error("the mesh must be held whole on every rank");
  if (wall.empty())
    throw std::invalid_argument("a distance needs at least one side set as the wall");
  std::set<libMesh::boundary_id_type> missing(wall.begin(), wall.end());
  const auto named = missing;
  std::set<std::pair<dof_id_type, unsigned int>> places; // in order, and each once
  for (const auto & [cell, side, set] : mesh.get_boundary_info().build_side_list())
    if (named.count(set))
      {
        places.emplace(cell, side);
        missing.erase(set);
      }
  if (!missing.empty())
    throw std::invalid_argument("the mesh has no side set " + std::to_string(*missing.begin()));

  std::vector<WallSide> sides;
  for (const auto & [cell, side] : places)
    {
      const auto piece = mesh.elem_ref(cell).build_side_ptr(side); // side_ptr() leaves a curved side's middle out
      WallSide s;
      switch (piece->type())
        {
        case libMesh::EDGE2:
          s.shape = WallSide::Shape::straight_edge;
          break;
        case libMesh::EDGE3:
          s.shape = WallSide::Shape::curved_edge;
          break;
        case libMesh::TRI3:
          s.shape = WallSide::Shape::triangle;
          break;
        case libMesh::QUAD4:
          s.shape = WallSide::Shape::face;
          break;
        default:
          throw std::invalid_argument("side " + std::to_string(side) + " of cell " + std::to_string(cell) + " is a " +
                                      libMesh::Utility::enum_to_string(piece->type()) + ", which has no wall distance");
        }
      s.number = piece->n_nodes();
      for (unsigned int k = 0; k < s.number; ++k)
        s.points[k] = piece->point(k), s.nodes[k] = piece->node_id(k);
      sides.push_back(s);
    }
  return sides;
}

FromWall wall_distance(const libMesh::MeshBase & mesh, const std::vector<libMesh::boundary_id_type> & wall)
{
  const auto sides = wall_sides(mesh, wall);
  return from_wall(mesh, sides, Tree(sides));
}

FromWall wall_distance_plain(const libMesh::MeshBase & mesh, const std::vector<libMesh::boundary_id_type> & wall)
{
  const auto sides = wall_sides(mesh, wall);
  return from_wall(mesh, sides, [&](const Point &, const auto &, const auto & look) {
    for (std::size_t s = 0; s < sides.size(); ++s)
      look(s);
  });
}

} // namespace meshgen
