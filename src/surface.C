#include "surface.h"

#include "faults.h"

#include "libmesh/elem.h"
#include "libmesh/enum_elem_type.h"
#include "libmesh/enum_to_string.h"
#include "libmesh/mesh_base.h"
#include "libmesh/node.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>

namespace meshgen
{

using libMesh::dof_id_type;
using libMesh::Point;
using libMesh::Real;

namespace
{

constexpr Real pi = 3.14159265358979323846;
constexpr Real flat = 1e-10; // as in faults.C

/// The quads on an edge, by its two nodes, the lower number first.
struct OnEdge
{
  std::size_t quad;
  unsigned int edge;
  bool up; // whether the quad goes along it from the lower number to the higher
};
using Edges = std::map<std::pair<dof_id_type, dof_id_type>, std::vector<OnEdge>>;

Edges edges_of(const Surface & s)
{
  Edges edges;
  for (std::size_t q = 0; q < s.quads.size(); ++q)
    for (unsigned int e = 0; e < 4; ++e)
      {
        const auto a = s.quads[q][e], b = s.quads[q][(e + 1) % 4];
        edges[std::minmax(a, b)].push_back({q, e, a < b});
      }
  return edges;
}

/// Sets that are joined two at a time.
class Joined
{
public:
  explicit Joined(std::size_t n) : to(n) { std::iota(to.begin(), to.end(), std::size_t(0)); }
  std::size_t of(std::size_t a)
  {
    while (to[a] != a)
      a = to[a] = to[to[a]];
    return a;
  }
  void join(std::size_t a, std::size_t b) { to[of(a)] = of(b); }

private:
  std::vector<std::size_t> to;
};

} // namespace

Ellipsoid::Ellipsoid(const Point & semi_axes) : axes(semi_axes)
{
  if (!(axes(0) > 0) || !(axes(1) > 0) || !(axes(2) > 0) || !std::isfinite(axes.norm()))
    throw std::invalid_argument("an ellipsoid's semi-axes are above 0");
}

Real Ellipsoid::beyond(const Point & x) const { return Point(x(0) / axes(0), x(1) / axes(1), x(2) / axes(2)).norm() - 1; }

Point Ellipsoid::onto(const Point & x) const
{
  // The nearest point is y with x - y = l grad(y^2 / a^2) / 2, so y_i = x_i a_i^2 / (a_i^2 + l). It is on the shape where the sum of (a_i x_i / (a_i^2 + l))^2
  // is 1. Above the largest pole that sum falls and is convex: Newton from where it is over 1 comes to the root from one side.
  Real l = -std::numeric_limits<Real>::infinity(), least = std::numeric_limits<Real>::infinity();
  for (unsigned int i = 0; i < 3; ++i)
    l = std::max(l, axes(i) * (std::abs(x(i)) - axes(i))), least = std::min(least, axes(i) * axes(i));
  l = std::max(l, -least * (1 - 1e-14)); // a point on a plane of symmetry has nothing at that plane's pole
  for (int turn = 0; turn < 200; ++turn)
    {
      Real f = -1, slope = 0;
      for (unsigned int i = 0; i < 3; ++i)
        {
          const Real under = axes(i) * axes(i) + l, t = axes(i) * x(i) / under;
          f += t * t, slope -= 2 * t * t / under;
        }
      if (turn == 0 && f < -1e-12)
        throw std::invalid_argument("a point deep inside an ellipsoid has no single nearest point on it");
      const Real next = l - f / slope;
      if (!(next > l))
        break;
      l = next;
    }
  Point y;
  for (unsigned int i = 0; i < 3; ++i)
    y(i) = x(i) * (axes(i) * axes(i) / (axes(i) * axes(i) + l));
  return y / (1 + beyond(y)); // the last digits
}

Point Ellipsoid::normal(const Point & x) const
{
  return Point(x(0) / (axes(0) * axes(0)), x(1) / (axes(1) * axes(1)), x(2) / (axes(2) * axes(2))).unit();
}

Point Ellipsoid::image(const Point & d) const { return Point(axes(0) * d(0), axes(1) * d(1), axes(2) * d(2)); }

Real Ellipsoid::size() const { return std::max({axes(0), axes(1), axes(2)}); }

Sphere::Sphere(Real radius) : radius(radius)
{
  if (!(radius > 0) || !std::isfinite(radius))
    throw std::invalid_argument("a sphere's radius is above 0");
}

Real Sphere::beyond(const Point & x) const { return x.norm() / radius - 1; }

Point Sphere::onto(const Point & x) const
{
  if (!(x.norm() > 1e-12 * radius))
    throw std::invalid_argument("a sphere's centre has no single nearest point on it");
  return x * (radius / x.norm());
}

Point Sphere::normal(const Point & x) const { return x.unit(); }

Point Sphere::image(const Point & direction) const { return direction * radius; }

void Surface::fill(libMesh::MeshBase & mesh) const
{
  if (mesh.n_nodes() != 0)
    throw std::invalid_argument("the mesh to build into is not empty");
  mesh.allow_renumbering(false);
  mesh.set_mesh_dimension(2);
  mesh.set_spatial_dimension(3);
  for (std::size_t i = 0; i < points.size(); ++i)
    mesh.add_point(points[i], i);
  for (std::size_t q = 0; q < quads.size(); ++q)
    {
      auto cell = libMesh::Elem::build(libMesh::QUAD4);
      cell->set_id(q);
      auto * e = mesh.add_elem(std::move(cell));
      for (unsigned int k = 0; k < 4; ++k)
        e->set_node(k, mesh.node_ptr(quads[q].at(k)));
    }
  mesh.cache_elem_data();
}

Surface surface_of(const libMesh::MeshBase & mesh)
{
  if (!mesh.is_serial())
    throw std::invalid_argument("a surface's mesh must be held whole on every rank");
  if (mesh.max_node_id() != mesh.n_nodes())
    throw std::invalid_argument("a surface's nodes are numbered from 0 with none left out");
  Surface s;
  s.points.resize(mesh.n_nodes());
  for (const auto * node : mesh.node_ptr_range())
    s.points[node->id()] = *node;
  for (const auto * e : mesh.element_ptr_range())
    {
      if (e->type() != libMesh::QUAD4)
        throw std::invalid_argument("cell " + std::to_string(e->id()) + " is a " + libMesh::Utility::enum_to_string(e->type()) + ": a surface is of QUAD4");
      s.quads.push_back({e->node_id(0), e->node_id(1), e->node_id(2), e->node_id(3)});
    }
  return s;
}

std::vector<Surface> cubed(const Shape & shape, unsigned int across, unsigned int levels)
{
  if (levels < 1 || levels > 16 || across < 1 || across % (1u << (levels - 1)))
    throw std::invalid_argument("a cube's face has one quad or more along it on the coarsest of its levels, and the number halves down to that");
  const int n = across;
  std::map<std::array<int, 3>, dof_id_type> known; // by the place on the cube, whose edges go from -n to n
  std::vector<Point> points;
  std::vector<Surface> out;
  for (int step = 1 << (levels - 1); step >= 1; step /= 2)
    {
      Surface s;
      for (unsigned int d = 0; d < 3; ++d)
        for (const int side : {-1, 1})
          {
            // (p, q, outward) is right-handed
            const unsigned int p = side > 0 ? (d + 1) % 3 : (d + 2) % 3, q = 3 - d - p;
            const auto node = [&](int i, int j) {
              std::array<int, 3> at;
              at[d] = side * n, at[p] = 2 * i - n, at[q] = 2 * j - n;
              const auto [found, fresh] = known.emplace(at, points.size());
              if (fresh)
                {
                  Point x;
                  for (unsigned int k = 0; k < 3; ++k)
                    x(k) = std::tan(pi / 4 * at[k] / n); // equal angles, and opposite ones exactly opposite
                  points.push_back(shape.image(x.unit()));
                }
              return found->second;
            };
            for (int i = 0; i < n; i += step)
              for (int j = 0; j < n; j += step)
                s.quads.push_back({node(i, j), node(i + step, j), node(i + step, j + step), node(i, j + step)});
          }
      s.points = points;
      out.push_back(std::move(s));
    }
  return out;
}

Surface split(const Surface & surface, const Shape & shape)
{
  Surface out;
  out.points = surface.points;
  std::map<std::pair<dof_id_type, dof_id_type>, dof_id_type> middle;
  const auto add = [&](const Point & x) {
    out.points.push_back(shape.onto(x));
    return dof_id_type(out.points.size() - 1);
  };
  for (const auto & q : surface.quads)
    {
      Surface::Quad m;
      Point centre;
      for (unsigned int e = 0; e < 4; ++e)
        {
          const auto a = q[e], b = q[(e + 1) % 4];
          const auto key = std::minmax(a, b);
          const auto found = middle.find(key);
          m[e] = found != middle.end() ? found->second : middle[key] = add((surface.points.at(a) + surface.points.at(b)) / 2);
          centre += surface.points[a] / 4;
        }
      const auto c = add(centre);
      for (unsigned int e = 0; e < 4; ++e)
        {
          // each keeps the quad's own first node first
          Surface::Quad part;
          part[e] = q[e], part[(e + 1) % 4] = m[e], part[(e + 2) % 4] = c, part[(e + 3) % 4] = m[(e + 3) % 4];
          out.quads.push_back(part);
        }
    }
  return out;
}

const char * words(SurfaceFaultKind kind)
{
  switch (kind)
    {
    case SurfaceFaultKind::bad_quad:
      return "quad flat or turned over at a corner";
    case SurfaceFaultKind::open_edge:
      return "edge of one quad only";
    case SurfaceFaultKind::crowded_edge:
      return "edge of more than two quads";
    case SurfaceFaultKind::turned_edge:
      return "edge whose two quads face opposite ways";
    case SurfaceFaultKind::inward_piece:
      return "closed piece that faces inward";
    case SurfaceFaultKind::pinched_node:
      return "node where pieces touch";
    case SurfaceFaultKind::coincident_nodes:
      return "two nodes at one place";
    case SurfaceFaultKind::unused_node:
      return "node of no quad";
    }
  return "";
}

std::size_t SurfaceReport::count(SurfaceFaultKind kind) const
{
  return std::count_if(faults.begin(), faults.end(), [&](const SurfaceFault & f) { return f.kind == kind; });
}

SurfaceReport look_over(const Surface & s)
{
  if (s.quads.empty())
    throw std::invalid_argument("a surface of no quads");
  Real far = 0;
  for (std::size_t i = 0; i < s.points.size(); ++i)
    {
      if (!std::isfinite(s.points[i].norm()))
        throw std::invalid_argument("the surface's node " + std::to_string(i) + " has a coordinate that is not a number");
      far = std::max(far, s.points[i].norm());
    }
  for (std::size_t q = 0; q < s.quads.size(); ++q)
    for (const auto i : s.quads[q])
      if (i >= s.points.size())
        throw std::invalid_argument("the surface's quad " + std::to_string(q) + " has a node " + std::to_string(i) + " that is not there");

  SurfaceReport r;
  // the quads: at each corner its two edges, against the quad's normal as a whole
  const Real roundoff = 1e-14 * far;
  std::vector<Real> shortest(s.points.size(), std::numeric_limits<Real>::infinity());
  std::vector<bool> used(s.points.size());
  for (std::size_t q = 0; q < s.quads.size(); ++q)
    {
      const auto x = [&](unsigned int k) -> const Point & { return s.points[s.quads[q][k % 4]]; };
      const Point whole = (x(2) - x(0)).cross(x(3) - x(1));
      Real least = 1;
      for (unsigned int k = 0; k < 4; ++k)
        {
          const Point on = x(k + 1) - x(k), back = x(k + 3) - x(k);
          const Real lengths = on.norm() * back.norm() * whole.norm();
          least = std::min(least, on.norm() > roundoff && back.norm() > roundoff && lengths > 0 ? on.cross(back) * whole / lengths : 0);
          const auto i = s.quads[q][k];
          used[i] = true;
          for (const Real h : {on.norm(), back.norm()})
            if (h > roundoff)
              shortest[i] = std::min(shortest[i], h);
        }
      r.smallest_corner = std::min(r.smallest_corner, least);
      if (!(least > flat))
        r.faults.push_back({SurfaceFaultKind::bad_quad, q, {}});
    }

  // the edges, and what they join
  const auto edges = edges_of(s);
  r.edges = edges.size();
  Joined pieces(s.quads.size()), corners(4 * s.quads.size()); // a quad's corners, those at one node joined over the edges there
  std::vector<bool> open(s.quads.size());
  for (const auto & [ends, on] : edges)
    {
      const std::vector<dof_id_type> nodes{ends.first, ends.second};
      bool sound = false;
      if (on.size() == 1)
        r.faults.push_back({SurfaceFaultKind::open_edge, on[0].quad, nodes});
      else if (on.size() > 2)
        r.faults.push_back({SurfaceFaultKind::crowded_edge, on[0].quad, nodes});
      else if (on[0].up == on[1].up)
        r.faults.push_back({SurfaceFaultKind::turned_edge, on[0].quad, nodes});
      else
        sound = true;
      const auto corner = [&](const OnEdge & o, bool lower) { return 4 * o.quad + (o.edge + (o.up == lower ? 0 : 1)) % 4; };
      for (const auto & o : on)
        {
          open[o.quad] = open[o.quad] || !sound;
          pieces.join(o.quad, on[0].quad);
          for (const bool lower : {true, false})
            corners.join(corner(o, lower), corner(on[0], lower));
        }
    }

  // each piece's volume, from a point of its own; one with a bad edge has none
  std::map<std::size_t, std::pair<Real, bool>> volumes;
  for (std::size_t q = 0; q < s.quads.size(); ++q)
    {
      const auto piece = pieces.of(q);
      auto & [volume, bad] = volumes[piece];
      bad = bad || open[q];
      const Point from = s.points[s.quads[piece][0]];
      const auto x = [&](unsigned int k) { return s.points[s.quads[q][k]] - from; };
      volume += (x(0) + x(1) + x(2) + x(3)) * (x(2) - x(0)).cross(x(3) - x(1)) / 24;
    }
  r.pieces = volumes.size();
  for (const auto & [piece, v] : volumes)
    if (!v.second && !(v.first > 0))
      r.faults.push_back({SurfaceFaultKind::inward_piece, piece, {}});

  // the nodes
  std::vector<std::size_t> fan(s.points.size(), std::numeric_limits<std::size_t>::max());
  std::vector<bool> pinched(s.points.size());
  for (std::size_t c = 0; c < 4 * s.quads.size(); ++c)
    {
      const auto i = s.quads[c / 4][c % 4];
      const auto its = corners.of(c);
      if (fan[i] == std::numeric_limits<std::size_t>::max())
        fan[i] = its;
      else if (fan[i] != its && !pinched[i])
        pinched[i] = true, r.faults.push_back({SurfaceFaultKind::pinched_node, c / 4, {i}});
    }
  std::vector<Real> reach;
  for (const Real h : shortest)
    reach.push_back(std::isfinite(h) ? std::max(roundoff, 1e-6 * h) : roundoff);
  for (const auto & [a, b] : close_pairs(s.points, reach))
    r.faults.push_back({SurfaceFaultKind::coincident_nodes, 0, {dof_id_type(a), dof_id_type(b)}});
  for (std::size_t i = 0; i < s.points.size(); ++i)
    if (!used[i])
      r.faults.push_back({SurfaceFaultKind::unused_node, 0, {dof_id_type(i)}});
  return r;
}

Real off_shape(const Surface & surface, const Shape & shape)
{
  Real most = 0;
  for (const auto & x : surface.points)
    most = std::max(most, (shape.onto(x) - x).norm());
  return most;
}

std::vector<std::array<Across, 4>> neighbours(const Surface & s)
{
  std::vector<std::array<Across, 4>> out(s.quads.size());
  for (const auto & [ends, on] : edges_of(s))
    {
      if (on.size() != 2 || on[0].up == on[1].up)
        throw std::invalid_argument("the surface's edge between nodes " + std::to_string(ends.first) + " and " + std::to_string(ends.second) +
                                    (on.size() == 2 ? " has two quads that face opposite ways" : " has " + std::to_string(on.size()) + " quads, not two"));
      out[on[0].quad][on[0].edge] = {on[1].quad, on[1].edge};
      out[on[1].quad][on[1].edge] = {on[0].quad, on[0].edge};
    }
  return out;
}

std::vector<Real> areas(const Surface & s)
{
  std::vector<Real> out;
  for (const auto & q : s.quads)
    {
      const Point &a = s.points[q[0]], &b = s.points[q[1]], &c = s.points[q[2]], &d = s.points[q[3]];
      const auto at = [&](Real u, Real v) { return ((b - a) * (1 - v) + (c - d) * v).cross((d - a) * (1 - u) + (c - b) * u).norm(); };
      const Real corners = at(0, 0) + at(1, 0) + at(1, 1) + at(0, 1), sides = at(0.5, 0) + at(1, 0.5) + at(0.5, 1) + at(0, 0.5);
      out.push_back((corners + 4 * sides + 16 * at(0.5, 0.5)) / 36);
    }
  return out;
}

} // namespace meshgen
