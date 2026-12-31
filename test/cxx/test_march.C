// The march of all columns through the shell: against the exact lines between spheres and confocal ellipsoids; and, on a field that the shell carries exactly, by
// itself, where only its steps are at fault and their fourth order shows that they end where the shell's coordinates have a kink.

#include "check.h"
#include "confocal.h"
#include "exact.h"
#include "march.h"

#include <array>
#include <cmath>

using namespace libMesh;
using meshgen::Column;
using meshgen::Ellipsoid;
using meshgen::Marching;
using meshgen::ShellField;
using meshgen::Sphere;

namespace
{

/// The largest and the r.m.s. of what is added
struct Off
{
  double most = 0, sum = 0;
  std::size_t n = 0;
  void add(double x) { most = std::max(most, x), sum += x * x, ++n; }
  double rms() const { return std::sqrt(sum / n); }
};

double order(double a, double b, double ratio) { return std::log(a / b) / std::log(ratio); }

/// A shell between radii 1 and 2 with, at its nodes, the direction A x for a diagonal A: linear in x, so the shell's own interpolation gives it back exactly.
ShellField linear(const Parallel::Communicator & comm, unsigned int n, const Point & a)
{
  ShellField f(comm, meshgen::cubed(Sphere(1), n)[0], Sphere(1), Sphere(2), {n, 0.1});
  for (std::size_t k = 0; k < f.shell.points.size(); ++k)
    for (int i = 0; i < 3; ++i)
      f.direction[k](i) = a(i) * f.shell.points[k](i);
  return f;
}

/// The lines of A x are x_i = X_i exp(a_i r). By the steps alone a column is off its line, to fourth order.
void steps(const Parallel::Communicator & comm)
{
  const Point a(1, 1.8, 0.5);
  const ShellField f = linear(comm, 6, a);
  Off off[3], length[3];
  std::size_t crossings = 0;
  for (int k = 0; k < 3; ++k)
    {
      const auto m = meshgen::march(f, {2u << k});
      crossings = m.crossings;
      CHECK(m.columns.size() == f.shell.columns);
      for (std::size_t i = 0; i < m.columns.size(); ++i)
        {
          const Point X = f.shell.at(i, 0), x = m.columns[i].points.back();
          int big = 0;
          for (int c = 1; c < 3; ++c)
            if (std::abs(X(c)) > std::abs(X(big)))
              big = c;
          const double r = std::log(x(big) / X(big)) / a(big);
          Point y;
          for (int c = 0; c < 3; ++c)
            y(c) = X(c) * std::exp(a(c) * r);
          off[k].add((x - y).norm());
          // the arc length: the integral of |A x| dr, by Simpson's rule on 200 parts
          double s = 0;
          for (int p = 0; p <= 200; ++p)
            {
              Point v;
              for (int c = 0; c < 3; ++c)
                v(c) = a(c) * X(c) * std::exp(a(c) * r * p / 200);
              s += v.norm() * (p == 0 || p == 200 ? 1 : p % 2 ? 4 : 2) * r / 600;
            }
          length[k].add(std::abs(m.columns[i].length() - s));
        }
      printf("  %u steps a layer: off by %.2e at most, %.2e r.m.s.; in length %.2e at most\n", 2u << k, off[k].most, off[k].rms(), length[k].most);
    }
  printf("  orders %.2f %.2f, in length %.2f %.2f; %zu crossings\n", order(off[0].most, off[1].most, 2), order(off[1].most, off[2].most, 2), order(length[0].most, length[1].most, 2),
         order(length[1].most, length[2].most, 2), crossings);
  CHECK(crossings > f.shell.columns); // or it tests nothing
  CHECK(order(off[0].rms(), off[1].rms(), 2) > 3.5 && order(off[1].rms(), off[2].rms(), 2) > 3.5 && order(off[1].most, off[2].most, 2) > 3.3);
  CHECK(order(length[0].rms(), length[1].rms(), 2) > 3.5 && order(length[1].rms(), length[2].rms(), 2) > 3.5);
  CHECK(off[2].most < 1e-5);
}

/// What a column keeps: as many points on each, at the same heights, each where its place in the shell says, its direction the line's and its field the shell's.
void kept(const Parallel::Communicator & comm)
{
  const Sphere body(1), outer(2);
  const ShellField f(comm, meshgen::cubed(body, 6)[0], body, outer, {5, 1e-2});
  const auto m = meshgen::march(f, {3});
  bool alike = true, inside = true, starts = true;
  double off = 0, turned = 0, field = 0;
  for (std::size_t i = 0; i < m.columns.size(); ++i)
    {
      const Column & c = m.columns[i];
      alike = alike && c.points.size() == 16 && c.places.size() == 16 && c.s.size() == 16;
      starts = starts && c.points[0] == f.shell.at(i, 0) && c.s[0] == 0 && c.phi(0) == 0 && std::abs(c.field.back() - 1) < 1e-9;
      for (std::size_t k = 0; k < c.points.size(); ++k)
        {
          const auto & p = c.places[k];
          alike = alike && std::abs(p.up - k / 3.) < 1e-14;
          inside = inside && std::min({p.u, p.v, 1 - p.u, 1 - p.v}) >= -1e-12;
          off = std::max(off, (c.points[k] - meshgen::at(f.shell, p)).norm());
          turned = std::max(turned, meshgen::degrees_between(c.along[k], c.points[k]));
          field = std::max(field, std::abs(c.field[k] - spheres.phi(c.points[k])));
          CHECK(std::abs(c.along[k].norm() - 1) < 1e-14);
        }
      CHECK(std::is_sorted(c.s.begin(), c.s.end()) && std::is_sorted(c.field.begin(), c.field.end()));
    }
  printf("  directions within %.2f degrees of the radius, the field within %.3f\n", turned, field);
  CHECK(alike && inside && starts && off < 1e-14 && turned < 3 && field < 0.05);
}

/// Between confocal bodies: how far a line's end is from the exact one's, and how far it is from the exact line on the way.
void lines(const Parallel::Communicator & comm, const Confocal & exact, const meshgen::Shape & body, const meshgen::Shape & outer, double typical_order, double most_order)
{
  const int sizes[3] = {8, 16, 24};
  Off end[3], way[3];
  double spacing = 0;
  for (int k = 0; k < 3; ++k)
    {
      const ShellField f(comm, meshgen::cubed(body, sizes[k])[0], body, outer, {unsigned(sizes[k]), 1e-4});
      const auto m = meshgen::march(f);
      for (std::size_t i = 0; i < m.columns.size(); ++i)
        {
          const auto & c = m.columns[i];
          end[k].add((c.points.back() - exact.line(c.points[0], exact.t)).norm());
          for (std::size_t p = 1; p < c.points.size(); ++p)
            way[k].add((c.points[p] - exact.line(c.points[0], exact.level(c.points[p]))).norm());
        }
      spacing = 0;
      for (const auto & q : f.shell.quads)
        spacing += (exact.line(f.shell.at(q[0], 0), exact.t) - exact.line(f.shell.at(q[1], 0), exact.t)).norm() / f.shell.quads.size();
      printf("  %2d: the ends are off by %.2e r.m.s. and %.2e at most, %.4f of a spacing; on the way %.2e at most\n", sizes[k], end[k].rms(), end[k].most, end[k].most / spacing, way[k].most);
    }
  const double typical = order(end[1].rms(), end[2].rms(), 1.5), most = order(end[1].most, end[2].most, 1.5);
  printf("  orders: r.m.s. %.2f, at most %.2f\n", typical, most);
  CHECK(typical > typical_order && most > most_order && end[2].most / spacing < 0.05 && way[2].most < 1.5 * end[2].most);
}

/// Beside a cube's corners the direction is off by the first order, and radii never leave that place: the largest error is of the first order. It is so at eight places only, and the r.m.s.
/// comes to the second order from below.
void between_spheres(const Parallel::Communicator & comm) { lines(comm, spheres, Sphere(1), Sphere(2), 1.45, 0.95); }
/// The sprint's bar V3
void between_ellipsoids(const Parallel::Communicator & comm) { lines(comm, ellipsoids, Ellipsoid(ellipsoids.axes), Ellipsoid(ellipsoids.around()), 1.8, 1.3); }

/// A place on a quad's edge is the same point from the quad on the other side, and coming back it is the same place.
void edges(const Parallel::Communicator & comm)
{
  const Sphere body(1), outer(2);
  const ShellField f(comm, meshgen::cubed(body, 3)[0], body, outer, {2, 0.2});
  double off = 0, back = 0;
  for (std::size_t q = 0; q < f.shell.quads.size(); ++q)
    for (unsigned int e = 0; e < 4; ++e)
      for (const double t : {0., 0.3, 1.})
        {
          const meshgen::Place p{q, e == 0 ? t : e == 1 ? 1 : e == 2 ? 1 - t : 0, e == 0 ? 0 : e == 1 ? t : e == 2 ? 1 : 1 - t, 1.4};
          const auto r = meshgen::over_edge(f.across, p, e);
          CHECK(r.quad == f.across[q][e].quad && r.up == p.up);
          off = std::max(off, (meshgen::at(f.shell, p) - meshgen::at(f.shell, r)).norm());
          const auto again = meshgen::over_edge(f.across, r, f.across[q][e].edge);
          back = std::max(back, std::abs(again.u - p.u) + std::abs(again.v - p.v) + (again.quad != q));
        }
  CHECK(off < 1e-15 && back < 1e-15);
}

/// A sideways velocity. About radii, one of c (axis x radius) makes each column a spiral that turns by c ln r about the axis on a cone, whose length is
/// (r - 1) sqrt(1 + c^2 sin^2). It is held for each step, which leaves an error of the first order in the steps.
void sideways(const Parallel::Communicator & comm)
{
  const ShellField f = linear(comm, 6, Point(1, 1, 1));
  const double c = 0.3;
  const Point axis(0, 0, 1);
  double turn[2], cone[2], length[2], leans = 0;
  bool front = true;
  for (const int k : {0, 1})
    {
      Marching how{8u << k};
      double last = -1;
      how.sideways = [&](const meshgen::Front & now, Real to) {
        front = front && now.up > last && to > now.up && std::abs(to - now.up - 1. / how.steps) < 1e-12 && now.points.size() == f.shell.columns;
        last = now.up;
        std::vector<Point> v;
        for (std::size_t i = 0; i < now.points.size(); ++i)
          {
            front = front && (meshgen::at(f.shell, now.places[i]) - now.points[i]).norm() < 1e-14 && meshgen::degrees_between(now.along[i], now.points[i]) < 1e-6 &&
                    std::abs(now.places[i].up - now.up) < 1e-14 && now.gone[i] >= now.points[i].norm() - 1 - 1e-12;
            v.push_back(axis.cross(now.points[i].unit()) * c + now.points[i] * 0.7); // the part along the line is to be left out
          }
        return v;
      };
      const auto m = meshgen::march(f, how);
      turn[k] = cone[k] = length[k] = 0;
      for (const auto & column : m.columns)
        {
          const Point X = column.points[0], x = column.points.back();
          const double r = x.norm(), sine = std::hypot(X(0), X(1));
          length[k] = std::max(length[k], std::abs(column.length() - (r - 1) * std::sqrt(1 + c * c * sine * sine)));
          cone[k] = std::max(cone[k], std::abs(x(2) / r - X(2)));
          // what it keeps is its own direction, with the slope c sin over the radius, and not the field's
          leans = std::max(leans, std::abs(std::tan(meshgen::degrees_between(column.along.back(), x) * pi / 180) - c * sine));
          if (sine > 1e-12)
            {
              double by = std::atan2(X(0) * x(1) - X(1) * x(0), X(0) * x(0) + X(1) * x(1));
              turn[k] = std::max(turn[k], std::abs(by - c * std::log(r)));
            }
        }
    }
  printf("  a turn of %.3f is off by %.2e and %.2e, the cone by %.2e and %.2e, the length by %.2e and %.2e\n", c * std::log(2.), turn[0], turn[1], cone[0], cone[1], length[0], length[1]);
  CHECK(front && turn[1] < 2e-3 && cone[1] < 1e-3 && length[1] < 1e-3 && leans < 1e-2);
  CHECK(order(turn[0], turn[1], 2) > 0.8 && order(cone[0], cone[1], 2) > 0.8 && order(length[0], length[1], 2) > 0.8);

  // nothing sideways is no sliding, to the bit
  Marching still;
  still.sideways = [&](const meshgen::Front & now, Real) { return std::vector<Point>(now.points.size()); };
  const auto a = meshgen::march(f), b = meshgen::march(f, still);
  bool same = true;
  for (std::size_t i = 0; i < a.columns.size(); ++i)
    same = same && a.columns[i].points == b.columns[i].points && a.columns[i].s == b.columns[i].s;
  CHECK(same);
}

/// A curve in space: between points kept on a helix it is off by the fourth order, and what is kept comes back.
void curve(const Parallel::Communicator &)
{
  double at[2], way[2];
  for (const int k : {0, 1})
    {
      const int n = 10 << k;
      const double a = 0.6, b = 0.8; // radius and rise: unit speed
      const auto point = [&](double s) { return Point(a * std::cos(s), a * std::sin(s), b * s); };
      const auto along = [&](double s) { return Point(-a * std::sin(s), a * std::cos(s), b); };
      meshgen::Curve<Point> c;
      for (int j = 0; j <= n; ++j)
        c.add(5. * j / n, point(5. * j / n), along(5. * j / n), j);
      CHECK(c.at(5. * 3 / n) == c.points[3] && c.length() == 5 && std::abs(c.phi(2.5) - n / 2.) < 1e-12 && std::abs(c.distance(n / 4.) - 1.25) < 1e-12);
      at[k] = way[k] = 0;
      for (int j = 0; j < 1000; ++j)
        {
          const double s = 0.005 * j;
          at[k] = std::max(at[k], (c.at(s) - point(s)).norm()), way[k] = std::max(way[k], (c.way(s) - along(s)).norm());
          CHECK(std::abs(c.way(s).norm() - 1) < 1e-14);
        }
    }
  CHECK(order(at[0], at[1], 2) > 3.8 && order(way[0], way[1], 2) > 2.8 && at[1] < 1e-4);
}

void refusals(const Parallel::Communicator & comm)
{
  ShellField f = linear(comm, 4, Point(1, 1, 1));
  CHECK(refuses([&] { meshgen::march(f, {0}); }, "one step or more"));
  Marching few;
  few.sideways = [](const meshgen::Front &, Real) { return std::vector<Point>(3); };
  CHECK(refuses([&] { meshgen::march(f, few); }, "one vector for each column"));
  auto back = f;
  for (std::size_t n = back.shell.node(0, 2); n < back.direction.size(); ++n)
    back.direction[n] *= -1;
  CHECK(refuses([&] { meshgen::march(back); }, "does not lead away"));
  auto lost = f;
  lost.direction[5](1) = std::nan("");
  CHECK(refuses([&] { meshgen::march(lost); }, "has no direction here"));
}

} // namespace

int main(int argc, char ** argv)
{
  return run_tests(argc, argv,
                   {{"a curve in space", curve},
                    {"over an edge", edges},
                    {"the steps alone", steps},
                    {"what a column keeps", kept},
                    {"lines between spheres", between_spheres},
                    {"lines between ellipsoids", between_ellipsoids},
                    {"a sideways velocity", sideways},
                    {"refusals", refusals}});
}
