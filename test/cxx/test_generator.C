// The generator whole: from an outline to nested meshes, where the answer is known. The tables it prints are the record in
// experiments/b2-generator/. The bars were agreed on 2026-12-28, before the code was written.

#include "check.h"
#include "exact.h"
#include "faults.h"
#include "generator.h"

#include "libmesh/boundary_info.h"
#include "libmesh/elem.h"
#include "libmesh/replicated_mesh.h"

#include <chrono>
#include <cstdio>
#include <fstream>
#include <sstream>

using namespace libMesh;
using meshgen::AlongWall;
using meshgen::arc;
using meshgen::axis_angle;
using meshgen::cross;
using meshgen::curve;
using meshgen::Family;
using meshgen::FieldSize;
using meshgen::Grid;
using meshgen::Line;
using meshgen::line;
using meshgen::Outline;
using meshgen::Request;

namespace
{

const double deg = pi / 180;
const Complex I(0, 1);

/// What every mesh must be: no fault found, its wall's nodes on the outline, each level's nodes nodes of the next.
void sound(const Parallel::Communicator & comm, const Family & family, const Request & r)
{
  for (std::size_t l = 0; l < family.levels.size(); ++l)
    {
      const auto & g = family.levels[l];
      for (const ElemType type : {QUAD4, QUAD9})
        {
          if (type == QUAD9 && ((g.across - (g.closed ? 0 : 1)) % 2 || (g.up - 1) % 2))
            continue;
          ReplicatedMesh mesh(comm);
          g.fill(mesh, type);
          const auto report = meshgen::look_over(mesh);
          CHECK(report.faults.empty() && report.smallest_scaled_jacobian > 0);
        }
      double wall = 0, nested = 0;
      for (unsigned int i = 0; i < g.across; ++i)
        wall = std::max(wall, std::abs(r.wall.at(r.wall.nearest(g.at(i, 0))) - g.at(i, 0)));
      CHECK(wall < 1e-12 * r.wall.length());
      if (l > 0)
        for (unsigned int i = 0; i < family.levels[l - 1].across; ++i)
          for (unsigned int j = 0; j < family.levels[l - 1].up; ++j)
            nested = std::max(nested, std::abs(family.levels[l - 1].at(i, j) - g.at(2 * i, 2 * j)));
      CHECK(nested <= 1e-12);
    }
  // the law is along the column and this is measured by chords: an arc that turns by b is longer than its chord by b^2 / 24
  const auto & g = family.levels[r.named];
  double bend = 0;
  for (unsigned int i = 0; i < g.across; ++i)
    for (unsigned int j = 2; j < g.up; ++j)
      bend = std::max(bend, std::abs(std::arg((g.at(i, j) - g.at(i, j - 1)) / (g.at(i, j - 1) - g.at(i, j - 2)))));
  CHECK(meshgen::measure(g).growth <= r.growth * (1 + 1e-5 + bend * bend / 24));
}

std::vector<double> even(double length, int n)
{
  std::vector<double> s;
  for (int k = 0; k <= n; ++k)
    s.push_back(k == n ? length : length * k / n);
  return s;
}

Request request(const Outline & wall, const std::vector<double> & nodes, double first, unsigned int layers, unsigned int levels = 1)
{
  Request r{wall};
  r.nodes = nodes;
  r.first = [first](double) { return first; };
  r.layers = layers, r.levels = levels;
  return r;
}

// ---------------------------------------------------------------------------------------------- the polar mesh

void concentric(const Parallel::Communicator & comm)
{
  const Outline whole({arc(0, -1, -2 * pi)}), half({arc(0, -1, -pi)});
  for (const auto & wall : {whole, half})
    for (const bool alike : {true, false})
      {
        const int n = 96;
        auto nodes = even(wall.length(), n);
        if (!alike) // spacings 10 to 1
          for (auto & s : nodes)
            s += 0.82 * wall.length() / (2 * pi) * std::sin(2 * pi * s / wall.length());
        nodes.back() = wall.length();
        auto r = request(wall, nodes, 1e-3, 56, 2);
        r.outer.distance = 0.7;
        r.neighbours = 1.2;
        const auto family = generate(comm, r);
        sound(comm, family, r);
        const auto & g = family.levels.back();
        const auto s = meshgen::heights({1e-3, 1.1, 56, 2, {}}, 0.7);
        double off = 0;
        for (unsigned int i = 0; i < g.across; ++i)
          for (unsigned int j = 0; j < g.up; ++j)
            off = std::max(off, std::abs(g.at(i, j) - wall.at(nodes[i]) * (1 + s[j])));
        std::printf("  %-5s nodes %-6s: off the polar mesh by %.1e\n", wall.kind() == Outline::Kind::closed ? "whole" : "half", alike ? "even" : "uneven", off);
        CHECK(off < (alike ? 1e-10 : 1e-6));
      }
}

// ---------------------------------------------------------------------------------------------- smooth shapes

/// Exact columns to set beside the mesh's: traced in a chart that evaluates the exact field (tested in test_lines.C)
template <class Shape>
struct Exact : meshgen::Chart
{
  Exact(const Shape & s, Complex start) : shape(s), from(start), way(shape.grad(start) / std::abs(shape.grad(start))) {}
  // in polar form about nothing: the chart is the plane itself, turned so that the line starts along `up`
  Here here(Real foot, Real up) const override
  {
    Here h;
    h.at = from + way * Complex(up * size, -foot);
    h.across = -I * way, h.rise = way * size;
    const Complex g = shape.grad(h.at);
    h.along = g / std::abs(g), h.phi = shape.phi(h.at);
    return h;
  }
  Real top() const override { return 1; }
  const Shape & shape;
  Complex from, way;
  double size = 1.3; // longer than any line of the two shapes
};

template <class Shape>
Line exact_line(const Shape & shape, Complex start)
{
  Line l;
  trace(Exact<Shape>(shape, start), 0, 0, l, {1e-13, 0.004});
  return l;
}

/// The largest distance of a mesh's node from its true place, the field's far surface being the shape's own
template <class Shape>
double off(const Parallel::Communicator & comm, const Shape & shape, const Outline & wall, const Outline & outer, int across,
           double level = 1)
{
  const int n = 60;
  auto r = request(wall, even(wall.length(), n), 1e-3, 56, 2);
  r.outer.curve = outer;
  r.outer.level = level;
  r.field.across = across, r.field.up = across * 4 / 3;
  const auto family = generate(comm, r);
  sound(comm, family, r);
  const auto & g = family.levels.back();
  double worst = 0;
  for (int i = 0; i <= n; ++i)
    {
      const auto l = exact_line(shape, wall.at(r.nodes[i]));
      const double length = l.distance(level);
      const auto s = meshgen::heights({1e-3, 1.1, 56, 2, {}}, length);
      for (unsigned int j = 0; j < g.up; ++j)
        worst = std::max(worst, std::abs(g.at(i, j) - l.at(s[j])));
      worst = std::max(worst, std::abs(family.lengths[i] - length));
    }
  return worst;
}

const Circles circles;
const Ellipses ellipses;

Outline circles_wall() { return Outline({arc(0, -1, -pi)}); }
Outline circles_outer() { return Outline({arc(circles.e, circles.e - circles.rho, -pi)}); }

Outline ellipse(double mu)
{
  std::vector<Complex> p;
  const int n = 2000;
  for (int k = 0; k <= n; ++k)
    p.push_back(ellipses.at(mu, double(k) / n));
  return Outline({curve(p, true, true)});
}

void smooth(const Parallel::Communicator & comm)
{
  const auto run = [&](const char * name, const auto & shape, const Outline & wall, const Outline & outer, double level, double bar) {
    double e[4];
    std::printf("  %-28s nodes off", name);
    for (int k = 0; k < 4; ++k)
      std::printf(" %9.2e", e[k] = off(comm, shape, wall, outer, 24 << k, level));
    std::printf("   orders");
    for (int k = 1; k < 4; ++k)
      std::printf(" %5.2f", std::log2(e[k - 1] / e[k]));
    std::printf("\n");
    CHECK(e[2] <= bar);
    for (int k = 2; k < 4; ++k)
      CHECK(std::log2(e[k - 1] / e[k]) >= 2.7);
  };
  std::printf("  field columns                                  24        48        96       192\n");
  run("off-centre circles", circles, circles_wall(), circles_outer(), 1, 1e-7);
  const auto wall = ellipse(ellipses.mu0), outer = ellipse(ellipses.mu0 + ellipses.depth);
  run("confocal ellipses", ellipses, wall, outer, 1, 2e-6);
  run("ellipses, to the level 0.5", ellipses, wall, outer, 0.5, 2e-6);

  // the mesh that ends at a level ends on that level's ellipse
  auto r = request(wall, even(wall.length(), 60), 1e-3, 56, 2);
  r.outer.curve = outer, r.outer.level = 0.5;
  r.field.across = 96, r.field.up = 128;
  const auto g = generate(comm, r).levels.back();
  double worst = 0;
  for (unsigned int i = 0; i < g.across; ++i)
    {
      const Complex z = g.at(i, g.up - 1);
      worst = std::max(worst, std::abs((ellipses.phi(z) - 0.5) / ellipses.grad(z)));
    }
  std::printf("  the outer nodes off the ellipse of that level: %.1e\n", worst);
  CHECK(worst < 2e-6);

  // the direction between the field's nodes beside the line of symmetry, where the interpolation reaches over it, and further in
  const meshgen::Shell shell(comm, wall, outer, r.field);
  std::array<double, 2> wrong{0, 0};
  for (int k = 1; k < 80; ++k)
    if (k % 8)
      for (const double up : {20.5, 64.5, 100.5, 126.5})
        for (const bool rear : {false, true})
          {
            const double foot = shell.spacing(rear ? wall.length() : 0) * k / 8;
            const auto h = shell.here(rear ? wall.length() - foot : foot, up);
            auto & w = wrong[k < 8 ? 0 : 1];
            w = std::max(w, angle(h.along, ellipses.grad(h.at)));
          }
  std::printf("  the direction off by %.1e degrees in the cells beside the axis, %.1e in the next nine\n", wrong[0], wrong[1]);
  CHECK(wrong[0] < 2 * wrong[1] && wrong[1] < 1e-3);

  // the conjugate function on the wall, which tells sliding where a line is
  double psi = 0;
  for (int k = 1; k < 100; ++k)
    {
      const double foot = wall.length() * k / 100;
      psi = std::max(psi, std::abs(shell.conjugate(foot) - shell.conjugate(0) -
                                   std::abs(ellipses.across(wall.at(foot), wall.at(0)))));
    }
  std::printf("  the conjugate function on the wall off by %.1e of its whole range\n", psi / (pi / ellipses.depth));
  CHECK(psi < 1e-5 * pi / ellipses.depth);
}

/// A nose far smaller than the body: an ellipse of half axes 1 and 0.01, whose nose has a radius of 1e-4, in the exact field between it and
/// a confocal one. Nodes are 2e-5 apart at the nose and 0.05 at most
void fine_nose(const Parallel::Communicator & comm)
{
  Ellipses slender;
  slender.c = std::sqrt(1 - 1e-4), slender.mu0 = std::atanh(0.01), slender.depth = 0.3;
  const auto drawn = [&](double mu) {
    std::vector<Complex> p;
    const int n = 4000;
    for (int k = 0; k <= n; ++k)
      p.push_back(slender.at(mu, double(k) / n));
    return Outline({curve(p, true, true)});
  };
  const auto wall = drawn(slender.mu0), outer = drawn(slender.mu0 + slender.depth);
  auto r = request(wall, wall_nodes(wall, 0.05, 1, 1.2, 4, 0, {{0, 2e-5}, {wall.length(), 2e-5}}), 1e-5, 80);
  r.outer.curve = outer, r.growth = 1.15;
  // The field's spacings are fine at the nose and grow away from it, so both the number and the growth are refined
  double worst[2] = {}, away[2] = {}; // the largest distance of a node from its true place; and of columns 0.01 or more from the ends
  for (int k = 0; k < 2; ++k)
    {
      r.field.across = 96 << k, r.field.growth = k ? 1.05 : 1.1;
      const auto family = generate(comm, r);
      sound(comm, family, r);
      const auto & g = family.levels[0];
      for (unsigned int i = 0; i < g.across; ++i)
        {
          const auto l = exact_line(slender, wall.at(r.nodes[i]));
          const auto s = meshgen::heights({1e-5, 1.15, 80, 1, {}}, l.distance(1));
          double off = 0;
          for (unsigned int j = 0; j < g.up; ++j)
            off = std::max(off, std::abs(g.at(i, j) - l.at(s[j])));
          worst[k] = std::max(worst[k], off);
          if (std::min(r.nodes[i], wall.length() - r.nodes[i]) > 0.01)
            away[k] = std::max(away[k], off);
        }
      std::printf("  field columns asked for %3u: %3u nodes on the wall, off by %.2e of the body's half length, %.2e away from the ends\n",
                  r.field.across, g.across, worst[k], away[k]);
    }
  CHECK(worst[0] < 2e-5 && worst[1] < worst[0] && std::log2(away[0] / away[1]) > 2.7);
}

Outline double_cone();

/// A hollow cylinder-flare, mm: back from 50.8 on a 10 degree bevel to a fillet at the leading edge, along the cylinder, up a 30 degree flare
struct Flare
{
  double radius;
  Outline wall() const
  {
    const Complex nose(radius, 32.5 - radius), low = nose + std::polar(radius, -100 * deg), corner(101.7, 32.5);
    return Outline({line(low + std::polar((50.8 - low.real()) / std::cos(10 * deg), -10 * deg), low), arc(nose, low, -170 * deg),
                    line({radius, 32.5}, corner), line(corner, corner + std::polar((219.99 - 101.7) / std::cos(30 * deg), 30 * deg))});
  }
  double arc_length() const { return radius * 170 * deg; }
  double nose(const Outline & w) const { return w.pieces()[0]->length() + arc_length() / 2; } ///< the fillet's middle
};

/// A fillet of 0.05 on a body 220 long: its field against a finer one, and two levels with the columns slid and not. Both ends differ
void fillet(const Parallel::Communicator & comm)
{
  const Flare flare{0.05};
  const auto wall = flare.wall();
  const double nose = flare.nose(wall), half = flare.arc_length() / 2;
  auto r = request(wall, wall_nodes(wall, 3, 1, 1.1, 2, 0, {{nose, 0.003, half}}), 1e-3, 64, 2);
  r.extension = 60, r.outer.distance = 2, r.growth = 1.15;
  double turned = 0; // the wall's cells round the fillet, on the finest
  for (std::size_t k = 0; k + 1 < r.nodes.size(); ++k)
    if (r.nodes[k] > nose - half && r.nodes[k + 1] < nose + half)
      turned += 1;
  const auto plain = generate(comm, r);
  sound(comm, plain, r);
  r.slide = {10, 0.05, 1.5, 4};
  const auto slid = generate(comm, r);
  sound(comm, slid, r);
  r.slide = {}, r.levels = 1;
  r.field.across *= 2, r.field.up *= 2, r.field.growth = 1.05;
  const auto fine = generate(comm, r);
  double off = 0, at = 0;
  for (std::size_t k = 0; k < fine.lines.size(); ++k)
    for (int j = 1; j <= 20; ++j)
      {
        const double s = plain.lengths[k] * std::pow(j / 20., 3);
        if (const double d = std::abs(plain.lines[k].at(s) - fine.lines[k].at(s)) / std::max(s, flare.radius); d > off)
          off = d, at = r.nodes[k] - nose;
      }
  std::printf("  %zu nodes on the wall, %.0f cells round the fillet; off a finer field's lines by %.1e of the height or the radius, at %.3f from the nose\n",
              r.nodes.size(), turned, off, at);
  for (const auto * f : {&plain, &slid})
    {
      const auto m = meshgen::measure(f->levels[0]);
      std::printf("  %-5s least scaled Jacobian %.3f, skew %.1f degrees, a layer's turn changes by %.1f at most\n", f == &plain ? "plain" : "slid",
                  m.scaled_jacobian, m.skew, m.turn_jump);
      CHECK(m.scaled_jacobian > 0.8);
    }
  CHECK(off < 1e-3 && turned >= 48);
}

/// Spacings wanted at places on the wall: met there, let go of at the growth asked for, and seen from across a corner
void wall_sizes(const Parallel::Communicator & comm)
{
  const Flare flare{0.05};
  const auto wall = flare.wall();
  const double nose = flare.nose(wall), half = flare.arc_length() / 2, edge = nose + half, corner = wall.corners()[0].at;
  const std::vector<meshgen::WallSize> wanted{{nose, 0.006, half}, {edge + 54, 0.3, 4}, {corner + 2, 0.1, 1}};
  const auto nodes = wall_nodes(wall, 1, 0.5, 1.1, 8, 0, wanted);
  double widest = 0, ratio = 1;
  for (std::size_t k = 0; k + 1 < nodes.size(); ++k)
    {
      const double gap = nodes[k + 1] - nodes[k];
      widest = std::max(widest, gap);
      for (const auto & w : wanted)
        if (nodes[k] >= w.at - w.band && nodes[k + 1] <= w.at + w.band)
          CHECK(gap <= w.size * (1 + 1e-9));
      if (k > 0)
        ratio = std::max({ratio, gap / (nodes[k] - nodes[k - 1]), (nodes[k] - nodes[k - 1]) / gap});
    }
  const auto at = std::find(nodes.begin(), nodes.end(), corner) - nodes.begin();
  std::printf("  %zu nodes, %.3f apart at most, neighbours differing by %.3f; beside the corner %.3f and %.3f\n", nodes.size(), widest, ratio,
              nodes[at] - nodes[at - 1], nodes[at + 1] - nodes[at]);
  CHECK(widest <= 1 && ratio < 1.1 * 1.001 && at % 8 == 0 && (nodes.size() - 1) % 8 == 0);
  CHECK(refuses([&] { wall_nodes(wall, 1, 0.5, 1.1, 8, 0, {{-1, 0.1}}); }, "not on the wall"));
  (void)comm;
}

/// How an outer boundary faces a stream, where it is known: a polygon about a circle, a boundary that turns in, and a mesh of ours
void facing_stream(const Parallel::Communicator & comm)
{
  Grid g;
  g.across = 4, g.up = 2;
  for (const Complex z : {Complex(0, 0), Complex(1, 0), Complex(2, 0), Complex(3, 0), Complex(0, 1), 1. + std::tan(20 * deg) * I + I,
                          2. + std::tan(20 * deg) * I + std::tan(7 * deg) * I + I, 3. + std::tan(20 * deg) * I + std::tan(5 * deg) * I + I})
    g.points.push_back(z);
  const auto in = facing(g, 3); // up at 20 degrees, at 7, then down at 2
  CHECK(std::abs(in.least + std::atan(std::tan(7 * deg) - std::tan(5 * deg)) / deg) < 1e-12 && in.column == 2);
  CHECK(std::abs(facing(g, std::polar(1., -10 * deg)).least - in.least - 10) < 1e-12); // a stream from above
  const Outline wall({arc(0, -1, -pi)});
  auto r = request(wall, even(wall.length(), 48), 1e-3, 56);
  r.outer.distance = 0.5;
  const auto round = generate(comm, r).levels[0];
  const auto rear = facing(round, 1);
  std::printf("  the rear of a circle's boundary: %.3f degrees, at column %u of 48\n", rear.least, rear.column);
  CHECK(rear.column == 47 && rear.least < -88);
  CHECK(refuses([&] { facing(g, 0); }, "a stream"));
}

/// A shock's fine cells close over a compression corner, where layers are rounded: they stay as fine as was asked, and the layers' turn
/// over the corner still halves with the mesh
void shock_corner(const Parallel::Communicator & comm)
{
  const auto wall = double_cone();
  const double a = std::tan(33 * deg), b = std::tan(60 * deg), size = 3e-3;
  std::vector<Complex> p;
  const auto front = [&](double x) { return 0.03 + a * x + (b - a) * 0.08 * std::log1p(std::exp((x - 1) / 0.08)); };
  for (int k = -20; k <= 200; ++k)
    p.push_back({2.5 * k / 200, front(2.5 * k / 200)});
  const Outline shock({curve(p)});
  auto r = request(wall, wall_nodes(wall, 0.02, 2.5e-3, 1.05, 4), 1e-4, 100, 3);
  r.growth = 1.15, r.extension = 2, r.outer.distance = 0.5, r.slide = {10, 0.025, 1.5, 4};
  r.shock = meshgen::ToShock{shock, size, 3};
  const auto family = generate(comm, r);
  sound(comm, family, r);
  std::printf("  level   sharpest turn of a layer from 0.03 to 0.4 above the corner, and of those within 0.05 of the shock   largest cell at the shock, of the size asked\n");
  double last = 0;
  for (int l = 0; l < 3; ++l)
    {
      const auto & g = family.levels[l];
      double turn = 0, near = 0, cell = 0;
      for (unsigned int i = 1; i + 1 < g.across; ++i)
        for (unsigned int j = 1; j + 1 < g.up; ++j)
          {
            const auto side = [&](Complex z) { // how far outside the front, near it
              const double x = z.real(), slope = a + (b - a) / (1 + std::exp((1 - x) / 0.08));
              return (z.imag() - front(x)) / std::hypot(1, slope);
            };
            const double s = r.nodes[i << (2 - l)], h = std::abs(g.at(i, j) - g.at(i, 0));
            if (std::abs(s - 1) > 0.3 || h < 0.03 || h > 0.4)
              continue;
            const double here = side(g.at(i, j)), bent = std::abs(std::arg((g.at(i + 1, j) - g.at(i, j)) / (g.at(i, j) - g.at(i - 1, j)))) / deg;
            turn = std::max(turn, bent);
            if (std::abs(here) < 0.05)
              near = std::max(near, bent);
            if (here > 0 && side(g.at(i, j - 1)) <= 0)
              cell = std::max(cell, std::abs(g.at(i, j) - g.at(i, j - 1)) * (1 << l) / size);
          }
      std::printf("  %5d %10.1f %10.1f %10.3f\n", l, turn, near, cell);
      if (l > 0)
        CHECK(turn < 0.65 * last);
      CHECK(cell > 0 && cell <= 1.02);
      last = turn;
    }
}

/// The solver's axis rule on the off-centre circles, nose and rear, beside the same mesh from exact lines
void axis(const Parallel::Communicator & comm)
{
  std::printf("  columns on the half body    nose    exact lines    rear    exact lines (degrees; the solver's limit 0.1)\n");
  const double bar[] = {0.1, 0.02, 0.0025};
  for (int k = 0; k < 3; ++k)
    {
      const int n = 24 << k;
      const auto wall = circles_wall();
      auto r = request(wall, even(wall.length(), n), 1e-3, 56);
      r.outer.curve = circles_outer();
      const auto family = generate(comm, r);
      sound(comm, family, r);
      const auto & g = family.levels[0];
      Grid exact = g;
      for (int i = 0; i <= n; ++i)
        {
          const auto l = exact_line(circles, wall.at(r.nodes[i]));
          const auto s = meshgen::heights({1e-3, 1.1, 56, 1, {}}, l.distance(1));
          for (unsigned int j = 0; j < g.up; ++j)
            exact.points[i + g.across * j] = l.at(s[j]);
        }
      for (unsigned int j = 0; j < g.up; ++j)
        for (const int i : {0, n})
          exact.points[i + g.across * j].imag(0);
      const double nose = axis_angle(g, false), nose0 = axis_angle(exact, false), rear = axis_angle(g, true), rear0 = axis_angle(exact, true);
      std::printf("  %12d %20.5f %12.5f %10.5f %12.5f\n", n, nose, nose0, rear, rear0);
      CHECK(nose < bar[k] && std::abs(nose - nose0) <= 0.1 * nose0 && std::abs(rear - rear0) <= 0.1 * rear0);
    }
}

// ---------------------------------------------------------------------------------------------- bodies that are closed for us

/// A1's half cylinder, carried on by five radii: how far the exit's column leans upstream from the wall's normal
void lean(const Parallel::Communicator & comm)
{
  const Outline wall({arc(0, -1, -pi / 2)});
  std::printf("  far surface   height   lean    A1's panels   (radii, degrees)\n");
  for (const auto & [gap, height, panels] : {std::array<double, 3>{0.5, 0.25, 4.648}, {2, 0.5, 12.45}, {2, 1, 14.09}, {5, 1, 21.37}, {5, 2, 24.72}})
    {
      auto r = request(wall, even(wall.length(), 48), 1e-3, 80);
      r.extension = 5;
      r.outer.distance = gap;
      const auto family = generate(comm, r);
      sound(comm, family, r);
      const auto & l = family.lines.back();
      double a = 0, b = l.length();
      for (int k = 0; k < 60; ++k)
        (l.at((a + b) / 2).imag() - 1 < height ? a : b) = (a + b) / 2;
      const Complex way = l.way(a);
      const double found = std::atan2(-way.real(), way.imag()) / deg;
      std::printf("  %8.1f %10.2f %8.3f %10.3f\n", gap, height, found, panels);
      CHECK(std::abs(found - panels) < 0.2);
    }
}

/// Upper half of a double cone, tip on y = 0: a 30 degree compression corner and a 55 degree convex one
Outline double_cone()
{
  const Complex a = std::polar(1., 25 * deg), b = a + std::polar(1., 55 * deg);
  return Outline({line(0, a), line(a, b), line(b, b + 1.)});
}

/// The mesh next to the corners against the corner's own law, whose lines are exact (tested in test_lines.C)
void corners(const Parallel::Communicator & comm)
{
  const auto wall = double_cone();
  const double ds = 1e-4;
  for (const unsigned int across : {192u, 384u})
    {
      auto r = request(wall, wall_nodes(wall, 0.02, ds, 1.2, 4), 1e-5, 160, 3);
      r.extension = 2;
      r.outer.distance = 0.5;
      r.rounding = 0; // the law is for equal distances
      r.field.across = across;
      const auto family = generate(comm, r);
      sound(comm, family, r);
      const auto m = meshgen::measure(family.levels.back());
      std::printf("  field columns %u: %zu nodes on the wall, smallest scaled Jacobian %.3f, skew %.1f degrees\n", across, r.nodes.size(),
                  m.scaled_jacobian, m.skew);
      std::printf("  corner  side   h/ds   off square, exact       next line, exact (of its spacing at the wall)   bisector\n");
      for (const auto & c : wall.corners())
        {
          const std::size_t k = std::min_element(r.nodes.begin(), r.nodes.end(), [&](double a, double b) {
                                  return std::abs(a - c.at) < std::abs(b - c.at);
                                }) - r.nodes.begin();
          CHECK(r.nodes[k] == c.at);
          const Complex at = wall.at(c.at), half = c.downstream * std::polar(1., c.angle / 2);
          for (const int side : {1, -1})
            for (const double times : {10., 100.})
              {
                const double d = std::abs(r.nodes[k + side] - r.nodes[k]), h = times * d;
                const auto law = [&](Complex p, Complex q, Complex way) {
                  const Complex rel = (q - p) * std::conj(way);
                  return std::array<double, 2>{std::atan2(rel.real(), std::abs(rel.imag())) / deg, std::abs(rel.imag()) / d};
                };
                Line next;
                leave_corner(wall, c, side * d, 2 * h, next);
                const auto exact = law(at + half * h, next.at(h), half);
                const Complex p = family.lines[k].at(h);
                const auto found = law(p, family.lines[k + side].at(h), family.lines[k].way(h));
                const double bent = std::abs(std::arg((p - at) / half)) / deg;
                std::printf("  %5.0f %5s %7.0f %9.2f %8.2f %12.4f %10.4f %28.1e\n", c.angle / deg, side > 0 ? "down" : "up", times, found[0], exact[0],
                            found[1], exact[1], bent);
                CHECK(std::abs(found[0] - exact[0]) < 1 && std::abs(found[1] / exact[1] - 1) < 0.03);
              }
        }
    }
}

/// A square: each corner's line is a diagonal, the shape's own symmetry
void bisector(const Parallel::Communicator & comm)
{
  const Outline square({line(-1. - I, -1. + I), line(-1. + I, 1. + I), line(1. + I, 1. - I), line(1. - I, -1. - I)});
  auto r = request(square, wall_nodes(square, 0.1, 1e-3, 1.2, 4), 1e-3, 64, 3);
  r.outer.distance = 1;
  const auto family = generate(comm, r);
  sound(comm, family, r);
  double off = 0;
  for (std::size_t k = 0; k < family.lines.size(); ++k)
    if (const Complex at = square.at(r.nodes[k]); std::abs(std::abs(at) - std::sqrt(2.)) < 1e-12)
      for (const auto z : family.lines[k].points)
        off = std::max(off, std::abs(cross(at, z)) / std::abs(at));
  // near a corner of any body the line is the bisector by construction
  const auto cone = double_cone();
  Request q = request(cone, wall_nodes(cone, 0.05, 1e-3, 1.2, 4), 1e-3, 64, 3);
  q.extension = 2, q.outer.distance = 0.5, q.rounding = 0; // only the lines are looked at
  const auto lines = generate(comm, q).lines;
  double near = 0;
  for (const auto & c : cone.corners())
    {
      const std::size_t k = std::find(q.nodes.begin(), q.nodes.end(), c.at) - q.nodes.begin();
      const Complex half = c.downstream * std::polar(1., c.angle / 2);
      for (const double h : {1e-6, 1e-4, 3e-4})
        near = std::max(near, std::abs(cross(half, lines[k].at(h) - cone.at(c.at))));
    }
  std::printf("  a square's corner lines off its diagonals, the whole way: %.1e; a double cone's off the bisectors, near them: %.1e\n", off, near);
  CHECK(off < 1e-9 && near < 1e-15);
}

/// A pointed body with its wall graded into the tip: the first column is the axis, square to the layers away from the tip, and only
/// the cells at the tip itself are skewed
void tip(const Parallel::Communicator & comm)
{
  const auto wall = double_cone();
  auto r = request(wall, wall_nodes(wall, 0.03, 3e-3, 1.15, 4, 1e-4), 1e-4, 64, 2);
  CHECK(std::abs(r.nodes[1] / 1e-4 - 1) < 0.2);
  r.growth = 1.15, r.extension = 2, r.outer.distance = 0.8;
  r.slide = {20, 0.025, 1.5, 4};
  const auto family = generate(comm, r);
  sound(comm, family, r);
  const auto & g = family.levels[0];
  double off = 0, far = 180;
  for (unsigned int j = 0; j < g.up; ++j)
    {
      off = std::max(off, std::abs(g.at(0, j).imag()));
      if (std::abs(g.at(0, j)) > 0.01)
        far = std::min(far, std::arg(g.at(1, j) - g.at(0, j)) / deg);
    }
  std::printf("  the first cell's Jacobian %.4f, the sine of the cone's angle %.4f; farther than 0.01 ahead, layers leave the axis at %.1f "
              "degrees or more\n", meshgen::measure(g).scaled_jacobian, std::sin(25 * deg), far);
  CHECK(off == 0 && far > 70 && std::abs(meshgen::measure(g).scaled_jacobian - std::sin(25 * deg)) < 2e-3);
}

/// A closed shape with no symmetry and its mirror image, which goes the other way round
void mirrored(const Parallel::Communicator & comm)
{
  const int n = 240;
  std::vector<Complex> p, q;
  for (int k = 0; k < n; ++k)
    {
      const double t = -2 * pi * k / n;
      p.push_back(std::polar(1 + 0.12 * std::cos(2 * t + 0.4) + 0.05 * std::sin(3 * t), t));
    }
  for (int k = 0; k < n; ++k)
    q.push_back(std::conj(p[(n - k) % n]));
  std::array<Grid, 2> g;
  for (int m = 0; m < 2; ++m)
    {
      const Outline wall({meshgen::closed_curve(m ? q : p)});
      auto nodes = even(wall.length(), 80);
      for (auto & s : nodes)
        s += (m ? -1 : 1) * 0.02 * (1 - std::cos(2 * pi * s / wall.length()));
      auto r = request(wall, nodes, 1e-3, 64, 2);
      r.outer.distance = 0.8;
      r.first = [&, m](double s) { return 1e-3 * (1 + 0.3 * (m ? -1 : 1) * std::sin(2 * pi * s / wall.length())); };
      const auto family = generate(comm, r);
      sound(comm, family, r);
      g[m] = family.levels.back();
    }
  double off = 0;
  for (unsigned int i = 0; i < 80; ++i)
    for (unsigned int j = 0; j < g[0].up; ++j)
      off = std::max(off, std::abs(std::conj(g[0].at(i, j)) - g[1].at((80 - i) % 80, j)));
  std::printf("  a mirrored outline gives the mirrored mesh to %.1e\n", off);
  CHECK(off < 1e-9);
}

/// Sliding on a field that is solved for, at a compression corner the wall is graded into, 100 to 1
void sliding(const Parallel::Communicator & comm)
{
  const auto wall = double_cone();
  auto r = request(wall, wall_nodes(wall, 0.025, 2.5e-4, 1.1, 4), 1e-4, 100, 3);
  r.extension = 2, r.outer.distance = 0.8;
  const auto plain = generate(comm, r);
  sound(comm, plain, r);
  const meshgen::Shell shell(comm, close_body(wall, 2), round_off(offset(close_body(wall, 2), 0.8), 0.8), r.field);
  const std::size_t corner = std::find(r.nodes.begin(), r.nodes.end(), wall.corners()[0].at) - r.nodes.begin();
  const auto uneven = [&](const Family & f, double height) { // over the side before the corner
    double wide = 0, narrow = 1e9;
    const double phi = f.lines[corner].phi(height);
    for (std::size_t k = 1; k <= corner; ++k)
      {
        const double gap = std::abs(f.lines[k].at(f.lines[k].distance(phi)) - f.lines[k - 1].at(f.lines[k - 1].distance(phi)));
        wide = std::max(wide, gap), narrow = std::min(narrow, gap);
      }
    return wide / narrow;
  };
  std::printf("  cap   largest tilt   smallest scaled Jacobian   skew   widest gap over narrowest at 0.1, 0.3, 0.7 up   across the corner\n");
  std::printf("  none %40.3f %6.1f %18.0f %8.0f %8.0f\n", meshgen::measure(plain.levels.back()).scaled_jacobian,
              meshgen::measure(plain.levels.back()).skew, uneven(plain, 0.1), uneven(plain, 0.3), uneven(plain, 0.7));
  double before = uneven(plain, 0.7);
  for (const double cap : {10., 20., 30.})
    {
      r.slide = {cap, 0.025, 1.5, 4};
      const auto family = generate(comm, r);
      sound(comm, family, r);
      double tilt = 0;
      for (std::size_t k = 0; k < family.lines.size(); ++k)
        {
          const auto & l = family.lines[k];
          CHECK(l.points[0] == plain.lines[k].points[0]);
          std::array<double, 2> at{r.nodes[k], 0};
          for (std::size_t j = 0; j < l.s.size(); j += 5)
            {
              if (l.s[j] < 0.01)
                continue;
              // where it is in the chart, from the last place: the direction there is the field's own
              at = shell.find(l.points[j], at[0]);
              tilt = std::max(tilt, angle(l.way(l.s[j]), shell.here(at[0], at[1]).along));
            }
        }
      for (const auto & c : wall.corners()) // their columns stay on the field's lines
        {
          const std::size_t k = std::find(r.nodes.begin(), r.nodes.end(), c.at) - r.nodes.begin();
          CHECK(family.lines[k].points == plain.lines[k].points);
        }
      const auto & top = family.levels.back();
      const auto gap = [&](std::size_t k) { return std::abs(top.at(k + 1, top.up - 1) - top.at(k, top.up - 1)); };
      const double jump = gap(corner - 1) / gap(corner);
      const auto m = meshgen::measure(family.levels.back());
      std::printf("  %3.0f %13.2f %26.3f %6.1f %18.1f %8.1f %8.1f %14.2f\n", cap, tilt, m.scaled_jacobian, m.skew, uneven(family, 0.1),
                  uneven(family, 0.3), uneven(family, 0.7), std::max(jump, 1 / jump));
      CHECK(tilt <= cap + 0.2);
      CHECK(uneven(family, 0.7) < before);
      before = uneven(family, 0.7);
    }
}

/// Cells at a made-up shock ahead of a cylinder, which leaves through the outer boundary downstream; and a first cell from a cell
/// Reynolds number, with a wall state in closed form
void targets(const Parallel::Communicator & comm)
{
  const Outline wall({arc(0, -1, -pi / 2)});
  // a hyperbola with its nose 0.22 off the body: the offset, 0.385 off, crosses it
  std::vector<Complex> p;
  for (int k = 0; k <= 200; ++k)
    {
      const double u = 2.2 * k / 200;
      p.push_back(k == 0 ? -1.22 : Complex(-1.22 - 1.6 + 1.6 * std::cosh(u), 1.35 * std::sinh(u)));
    }
  const Outline shock({curve(p, true, false)});
  const auto density = [](double s) { return 0.076 * (0.07 + 0.93 * std::pow(std::cos(s), 2)); };
  auto r = request(wall, even(wall.length(), 96), 0, 125, 3);
  r.extension = 3, r.outer.distance = 0.6;
  r.first = [&](double s) { return meshgen::first_cell(5, density(s), 737, 5.3e-5) * 10; }; // the radius is 1 here and 0.1 m there
  r.shock = meshgen::ToShock{shock, 2.4e-3, 2};
  r.neighbours = 1.3;
  const auto family = generate(comm, r);
  sound(comm, family, r);
  const auto & g = family.levels[0];
  double reynolds = 0, largest = 0, change = 0, last = 0, before = 0;
  int crossed = 0;
  for (unsigned int i = 0; i < g.across; ++i)
    {
      const double s = r.nodes[4 * i];
      reynolds = std::max(reynolds, std::abs(density(s) * 737 * std::abs(g.at(i, 1) - g.at(i, 0)) / 10 / 5.3e-5 / 5 - 1));
      // where the shock is outside, the last cell grows with the distance to it: by ln(growth) a unit, and the cap's own small change
      const double top = std::abs(g.at(i, g.up - 1) - g.at(i, g.up - 2)),
                   at = meshgen::crossing(family.lines[4 * i], family.lengths[4 * i], shock).value();
      if (i > 0)
        change = std::max(change, std::abs(top - last) - std::log(r.growth) * std::abs(at - before));
      last = top, before = at;
      for (unsigned int j = 1; j < g.up; ++j)
        {
          const auto side = [&](Complex z) { return meshgen::dot(shock.outward(shock.nearest(z)), z - shock.at(shock.nearest(z))); };
          if (side(g.at(i, j - 1)) <= 0 && side(g.at(i, j)) > 0)
            ++crossed, largest = std::max(largest, std::abs(g.at(i, j) - g.at(i, j - 1)));
        }
    }
  std::printf("  cell Reynolds number off by %.1e; %d of %u columns cross the shock, the largest cell there %.3f of the size asked\n", reynolds,
              crossed, g.across, largest / 2.4e-3);
  std::printf("  the last cell changes by at most %.1e more than the shock's distance has it\n", change);
  CHECK(reynolds < 1e-6 && largest <= 2.4e-3 && crossed > 10 && change < 0.1 * 2.4e-3);

  // cells at the shock that may grow to twice the size on the way round
  r.levels = 1, r.nodes = even(wall.length(), 24);
  r.shock->times = [&](double s) { return 1 + s / wall.length(); };
  const auto relaxed = generate(comm, r);
  double over = 0, most = 0;
  for (unsigned int i = 0; i < relaxed.levels[0].across; ++i)
    {
      const auto & h = relaxed.levels[0];
      const double at = meshgen::crossing(relaxed.lines[i], relaxed.lengths[i], shock).value();
      double s = 0;
      for (unsigned int j = 1; j < h.up; ++j)
        {
          const double cell = std::abs(h.at(i, j) - h.at(i, j - 1));
          if (s < at && s + cell >= at)
            over = std::max(over, cell / (2.4e-3 * r.shock->times(r.nodes[i]))), most = std::max(most, cell);
          s += cell;
        }
    }
  std::printf("  let grow to twice: at most %.3f of what each column allows, the largest %.2f of the nose's\n", over, most / 2.4e-3);
  CHECK(over <= 1 && most > 1.1 * 2.4e-3);

  // too few layers: the number named does for every column, and one fewer does not. With cells that
  // shrink on the way round, the first column is not the one that needs most
  r.layers = 60;
  r.shock->times = [&](double s) { return 1 - 0.6 * s / wall.length(); };
  std::string said;
  try
    {
      generate(comm, r);
    }
  catch (const std::invalid_argument & e)
    {
      said = e.what();
    }
  CHECK(said.find("up to ") != std::string::npos && said.find("at arc length 0.000000") == std::string::npos);
  std::printf("  refused: %s\n", said.c_str());
  r.layers = std::stoul(said.substr(said.find("up to ") + 6));
  CHECK(generate(comm, r).levels.size() == 1);
  r.layers -= 1;
  CHECK(refuses([&] { generate(comm, r); }, "up to " + std::to_string(r.layers + 1)));
}

/// Layers over a compression corner: with equal distances they dip into a V sharper than the wall, and more so on finer meshes.
/// Rounded, the turn a little way up halves with the mesh, and what was asked for stays
void rounding(const Parallel::Communicator & comm)
{
  const auto wall = double_cone();
  const double corner = 1;
  auto r = request(wall, wall_nodes(wall, 0.02, 2.5e-3, 1.05, 4), 1e-4, 72, 3);
  r.growth = 1.15, r.extension = 2, r.outer.distance = 0.5;
  r.slide = {20, 0.025, 1.5, 4};
  Family family[2];
  for (const bool on : {false, true})
    {
      r.rounding = on ? 0.5 : 0;
      family[on] = generate(comm, r);
      sound(comm, family[on], r); // the growth among the rest
    }
  double last[2] = {0, 0};
  std::printf("  level   a layer's sharpest turn from 0.03 to 0.3 above the corner, degrees: equal distances, rounded\n");
  for (int l = 0; l < 3; ++l)
    {
      double turn[2] = {0, 0};
      for (const bool on : {false, true})
        {
          const auto & g = family[on].levels[l];
          for (unsigned int i = 1; i + 1 < g.across; ++i)
            for (unsigned int j = 1; j + 1 < g.up; ++j)
              if (const double h = std::abs(g.at(i, j) - g.at(i, 0)); h > 0.03 && h < 0.3 && std::abs(r.nodes[i << (2 - l)] - corner) < 0.05)
                turn[on] = std::max(turn[on], std::abs(std::arg((g.at(i + 1, j) - g.at(i, j)) / (g.at(i, j) - g.at(i - 1, j)))) / deg);
        }
      std::printf("  %5d %10.1f %10.1f\n", l, turn[0], turn[1]);
      CHECK(turn[0] > 30 && turn[1] < 15);
      if (l > 0)
        CHECK(turn[0] > last[0] && turn[1] < 0.65 * last[1]);
      last[0] = turn[0], last[1] = turn[1];
    }
  // the wall, the outer boundary and the first cells stay
  const auto & a = family[0].levels[0], & b = family[1].levels[0];
  double first = 0, ends = 0;
  for (unsigned int i = 0; i < a.across; ++i)
    {
      first = std::max(first, std::abs(std::abs(b.at(i, 1) - b.at(i, 0)) / 1e-4 - 1));
      ends = std::max({ends, std::abs(a.at(i, 0) - b.at(i, 0)), std::abs(a.at(i, a.up - 1) - b.at(i, b.up - 1))});
    }
  std::printf("  first cells within %.1e of what was asked; wall and outer boundary moved by %.1e\n", first, ends);
  CHECK(first < 1e-4 && ends == 0);
  // no compression corner, nothing to round: the same mesh to the last digit
  const Outline round({arc(0, -1, -pi / 2)});
  auto s = request(round, even(round.length(), 32), 1e-3, 60);
  s.extension = 2, s.outer.distance = 0.4;
  const auto with = generate(comm, s);
  s.rounding = 0;
  CHECK(with.levels[0].points == generate(comm, s).levels[0].points);
}

/// A gentler curve of first cells: what the mean does to curves whose mean is known, and to the layers of a cylinder whose first
/// cells stop growing at once, 80 degrees from the nose
void easing(const Parallel::Communicator & comm)
{
  const double reach = 0.3;
  const auto line = meshgen::eased([](double s) { return 1e-6 * std::exp(3 * s); }, reach),
             bowl = meshgen::eased([](double s) { return std::exp(s * s); }, reach);
  double off = 0, bowl_off = 0;
  for (const double s : {-1., 0., 0.37, 2.})
    {
      off = std::max(off, std::abs(line(s) / (1e-6 * std::exp(3 * s)) - 1));
      // the weight (1 + cos) / 2 on -1 to 1 has x^2 at 1/3 - 2/pi^2 in the mean
      bowl_off = std::max(bowl_off, std::abs(std::log(bowl(s)) - s * s - reach * reach * (1. / 3 - 2 / (pi * pi))));
    }
  std::printf("  an even rise is left alone to %.1e; a parabola's mean is off by %.1e\n", off, bowl_off);
  CHECK(off < 1e-13 && bowl_off < 1e-6);
  CHECK(refuses([] { meshgen::eased(nullptr, 1); }, "reach above 0") && refuses([] { meshgen::eased([](double) { return 1; }, 0); }, "reach above 0"));

  const Outline wall({arc(0, -1, -pi / 2)});
  const auto bent = meshgen::stations({0, 30 * deg, 60 * deg, 80 * deg}, {1e-5, 1.4e-5, 4e-5, 1.2e-4});
  double jump[2], place = 0;
  for (const bool gentle : {false, true})
    {
      auto r = request(wall, even(wall.length(), 96), 0, 120);
      r.extension = 3, r.outer.distance = 0.6, r.neighbours = 1.3, r.growth = 1.15;
      r.first = gentle ? meshgen::eased(bent, 12 * deg) : bent;
      const auto family = generate(comm, r);
      sound(comm, family, r);
      const auto m = meshgen::measure(family.levels[0]);
      jump[gentle] = m.turn_jump;
      if (!gentle)
        place = r.nodes[m.turn_column] / deg;
      for (const double s : {0., 30., 60.})
        CHECK(std::abs(r.first(s * deg) / bent(s * deg) - 1) < 0.03);
    }
  std::printf("  a layer's turn changes by up to %.2f degrees, %.0f degrees from the nose; eased, %.2f\n", jump[0], place, jump[1]);
  CHECK(jump[1] < jump[0] / 2 && std::abs(place - 80) < 3);
}

/// Side sets by a solver's own numbers: each on its side of the mesh
void side_numbers(const Parallel::Communicator & comm)
{
  const Outline wall({arc(0, -1, -pi / 2)});
  auto r = request(wall, even(wall.length(), 8), 1e-2, 24);
  r.extension = 2, r.outer.distance = 0.4, r.field.across = 48, r.field.up = 48;
  const auto g = generate(comm, r).levels[0];
  ReplicatedMesh mesh(comm);
  g.fill(mesh, QUAD4, {1, 3, 4, 2});
  CHECK(meshgen::look_over(mesh).faults.empty());
  const auto & sets = mesh.get_boundary_info();
  int count[5] = {};
  for (const auto & [cell, side, id] : sets.build_side_list())
    {
      CHECK(id >= 1 && id <= 4);
      ++count[id];
      for (const auto n : mesh.elem_ptr(cell)->nodes_on_side(side))
        {
          const auto node = mesh.elem_ptr(cell)->node_id(n);
          const unsigned int i = node % g.across, j = node / g.across;
          CHECK(id == 1 ? j == 0 : id == 3 ? j == g.up - 1 : id == 4 ? i == 0 : i == g.across - 1);
        }
    }
  CHECK(count[1] == 8 && count[3] == 8 && count[4] == 24 && count[2] == 24);
  CHECK(sets.get_sideset_name(3) == "outer" && sets.get_sideset_name(2) == "end_2");
  ReplicatedMesh other(comm);
  CHECK(refuses([&] { g.fill(other, QUAD4, {1, 2, 2, 4}); }, "four numbers"));
}

/// A pointed double cone behind a stretch of the axis, its first column at constant x. The same mesh is made another way: the body's
/// right half by itself, turned on its side, with that plane as the line of symmetry
void inflow_plane(const Parallel::Communicator & comm)
{
  const double ahead = 0.3, extension = 1.5;
  const Complex start = -ahead, a = std::polar(1., 25 * deg), b = a + std::polar(1., 55 * deg), end = b + 0.5;
  const Outline wall({line(start, 0), line(0, a), line(a, b), line(b, end)});
  auto r = request(wall, wall_nodes(wall, 0.04, 0.01, 1.1, 4, 0, {{ahead, 2e-3, 0}}), 1e-3, 48, 3);
  r.inflow = true, r.extension = extension, r.outer.distance = 0.3, r.growth = 1.2, r.field.across = 384;
  const auto family = generate(comm, r);
  sound(comm, family, r);

  const auto turned = [&](Complex z) { return I * (z - start); };
  const Complex far = end + extension;
  const double radius = (far.imag() + extension) / 2;
  const Complex centre = far - I * radius, low = centre - I * radius;
  const Outline half({line(turned(start), turned(0)), line(turned(0), turned(a)), line(turned(a), turned(b)), line(turned(b), turned(far)),
                      arc(turned(centre), turned(far), -pi), line(turned(low), turned({start.real(), low.imag()}))});
  CHECK(half.kind() == Outline::Kind::half);
  auto nodes = r.nodes;
  const std::size_t n = nodes.size();
  const double rest = half.length() - wall.length();
  const int more = 4 * int(std::ceil(rest / 0.2));
  for (int k = 1; k <= more; ++k)
    nodes.push_back(k == more ? half.length() : wall.length() + rest * k / more);
  auto q = request(half, nodes, 1e-3, 48, 3);
  q.outer.distance = 0.3, q.growth = 1.2, q.field.across = 192;
  const auto & g = family.levels.back();
  double off = 0, coarser = 0;
  for (const unsigned int by : {2u, 1u}) // the field's own mesh, for both
    {
      auto r2 = r, q2 = q;
      r2.field.across /= by, r2.field.up /= by, q2.field.across /= by, q2.field.up /= by;
      r2.field.growth = q2.field.growth = by == 1 ? 1.1 : 1.21;
      coarser = off;
      const auto one = generate(comm, r2).levels.back(), other = generate(comm, q2).levels.back();
      off = 0;
      std::size_t where = 0;
      for (std::size_t i = 0; i < n; ++i)
        for (unsigned int j = 0; j < g.up; ++j)
          if (const double d = std::abs(turned(one.at(i, j)) - other.at(i, j)); d > off)
            off = d, where = i;
      std::printf("  against the half turned on its side, the field's mesh %u times as coarse: %.1e, at arc length %.2f\n", by, off, r.nodes[where]);
    }
  double lean = 0; // of the first column as it was traced, before it is put on the plane
  for (const Complex z : family.lines.front().points)
    lean = std::max(lean, std::abs(z.real() - start.real()));
  // about the tip the smallest sine of an angle between a layer and a column: 77.5 degrees next to the wall
  const auto & coarse = family.levels.front();
  unsigned int tip = 0;
  while (std::abs(coarse.at(tip, 0)) > 1e-12)
    ++tip;
  double least = 1;
  for (int i = int(tip) - 1; i <= int(tip) + 1; ++i)
    for (unsigned int j = 0; j < 10; ++j)
      for (const int side : {-1, 1})
        {
          const Complex along = coarse.at(i + side, j) - coarse.at(i, j), rise = coarse.at(i, j + 1) - coarse.at(i, j);
          least = std::min(least, std::abs(cross(along, rise)) / std::abs(along) / std::abs(rise));
        }
  std::printf("  the first column off its plane as traced: %.1e; least sine of an angle at the tip %.4f\n", lean, least);
  CHECK(off < 1e-4 && off < coarser / 4 && lean < 1e-9 && least > std::sin(70 * deg));
  for (unsigned int j = 0; j < g.up; ++j)
    CHECK(g.at(0, j).real() == start.real() && (j == 0 || g.at(0, j).imag() > g.at(0, j - 1).imag()));

  // the axis has a side set of its own, and the inflow plane may share the outer boundary's
  for (const auto type : {QUAD4, QUAD9})
    for (const bool shared : {false, true})
      {
        ReplicatedMesh mesh(comm);
        meshgen::SideNumbers numbers{1, 3, boundary_id_type(shared ? 3 : 4), 2};
        numbers.axis = 5, numbers.ahead = tip;
        if (type == QUAD9 && (tip % 2 || (coarse.across - 1) % 2))
          {
            CHECK(refuses([&] { coarse.fill(mesh, type, numbers); }, "whole cells"));
            continue;
          }
        coarse.fill(mesh, type, numbers);
        CHECK(meshgen::look_over(mesh).faults.empty());
        const auto & sets = mesh.get_boundary_info();
        for (const auto & [cell, side, id] : sets.build_side_list())
          for (const auto k : mesh.elem_ptr(cell)->nodes_on_side(side))
            {
              const Point z = mesh.elem_ptr(cell)->point(k);
              if (id == 5)
                CHECK(z(1) == 0 && z(0) <= 0);
              else if (id == 1)
                CHECK(z(0) >= 0 && std::abs(wall.at(wall.nearest({z(0), z(1)})) - Complex(z(0), z(1))) < 1e-2);
              else if (id == 4)
                CHECK(z(0) == start.real());
            }
        CHECK(sets.get_sideset_name(5) == "axis" && sets.get_sideset_name(3) == "outer");
      }
  ReplicatedMesh none(comm);
  meshgen::SideNumbers same{1, 3, 4, 2};
  same.axis = 1, same.ahead = tip;
  CHECK(refuses([&] { coarse.fill(none, QUAD4, same); }, "one more"));
  same.axis = 5, same.ahead = coarse.across - 1;
  ReplicatedMesh another(comm);
  CHECK(refuses([&] { coarse.fill(another, QUAD4, same); }, "not all of the wall"));
  // a stretch so short that the tip's normal crosses the plane below the outer boundary
  const Outline brief({line(-0.05, 0), line(0, a), line(a, b), line(b, end)});
  auto s = request(brief, wall_nodes(brief, 0.04, 0.01, 1.1, 4, 0, {{0.05, 2e-3, 0}}), 1e-3, 48, 3);
  s.inflow = true, s.extension = extension, s.growth = 1.2, s.field.across = 384;
  std::vector<Complex> p; // it leaves the plane aslant, so that with its image it points at the body there
  for (int k = 0; k <= 200; ++k)
    {
      const double x = 1.95 * k / 200, low = std::tan(31 * deg), high = std::tan(62 * deg);
      p.push_back({x - 0.05, 0.2 + low * x + (high - low) * 0.08 * std::log1p(std::exp((x - 0.95) / 0.08))});
    }
  s.outer.curve = meshgen::mirror_body(Outline({curve(p)}), 2.2);
  sound(comm, generate(comm, s), s);
  auto wrong = q;
  wrong.inflow = true;
  CHECK(refuses([&] { generate(comm, wrong); }, "inflow plane"));
}

/// The cylinder's existing levels: their wall nodes, layer counts, outer boundary and first cells at five places, on field lines.
void cylinder(const Parallel::Communicator & comm)
{
  std::ifstream file(TEST_DATA "/cylinder.txt");
  const auto numbers = [&](const std::string & name) {
    std::string text;
    while (std::getline(file, text) && text.rfind(name, 0) != 0)
      ;
    std::vector<std::vector<double>> rows(std::stoi(text.substr(name.size())));
    for (auto & row : rows)
      {
        std::getline(file, text);
        std::istringstream in(text);
        for (double v; in >> v;)
          row.push_back(v);
      }
    return rows;
  };
  const auto first = numbers("first "), today = numbers("levels "), columns = numbers("columns ");
  const double R = 0.1, nose = 0.05 + pi / 2 * R;
  const Outline wall({line({0.15, -R}, {R, -R}), arc(R, {R, -R}, -pi), line({R, R}, {0.15, R})});
  std::vector<Complex> far;
  std::vector<double> nodes;
  double wall_off = 0;
  for (const auto & c : columns)
    {
      const Complex w(c[0], c[1]);
      nodes.push_back(wall.nearest(w));
      wall_off = std::max(wall_off, std::abs(wall.at(nodes.back()) - w));
      far.push_back({c[2], c[3]});
    }
  nodes.back() = wall.length();
  CHECK(wall_off < 1e-9);
  Request r{wall};
  r.nodes = nodes;
  r.extension = 5 * R;
  r.outer.curve = close_body(Outline({curve(far)}), 4 * R);
  std::vector<double> places, cells;
  for (const auto & f : first)
    places.push_back(f[0]), cells.push_back(f[1]);
  const auto half = meshgen::stations(places, cells);
  r.first = [&](double s) { return half(std::abs(s - nose)); };
  r.growth = 1.10, r.layers = 100, r.named = 1, r.levels = 4;
  const auto start = std::chrono::steady_clock::now();
  const auto family = generate(comm, r);
  const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
  sound(comm, family, r);
  std::printf("  made in %.1f s, %zu nodes on the finest\n", seconds, family.levels.back().points.size());
  std::printf("  level   scaled Jacobian       largest nose cell      nose layers' angle   turn jump        growth           first cells' ratio   skew\n");
  for (int l = 0; l < 4; ++l)
    {
      const auto & g = family.levels[l];
      const auto m = meshgen::measure(g);
      const unsigned int mid = g.across / 2;
      double cell = 0;
      for (unsigned int j = 1; j < g.up; ++j)
        cell = std::max(cell, std::abs(g.at(mid, j) - g.at(mid, j - 1)));
      // the upper half, whose first column is the nose's
      Grid upper;
      upper.across = g.across - mid, upper.up = g.up;
      double mirror = 0;
      for (unsigned int j = 0; j < g.up; ++j)
        for (unsigned int i = mid; i < g.across; ++i)
          {
            upper.points.push_back(i == mid ? g.at(i, j).real() : g.at(i, j));
            mirror = std::max(mirror, std::abs(g.at(i, j) - std::conj(g.at(2 * mid - i, j))));
          }
      const double flat = axis_angle(upper, false);
      std::printf("  %3d %8.3f (%.3f) %12.2e (%.2e) %14.4f %12.2f (%.2f) %8.3f (%.3f) %8.4f (%.4f) %10.1f\n", l - 1, m.scaled_jacobian, today[l][0],
                  cell, today[l][1], flat, m.turn_jump, today[l][2], m.growth, today[l][3], m.first_cells, today[l][4], m.skew);
      CHECK(m.scaled_jacobian >= 0.86 && cell <= today[l][1] && flat < 0.1);
      CHECK(mirror < 2e-6 * R); // the field's own accuracy: its nodes are not laid out symmetrically about the nose
    }
  const auto & g = family.levels.back();
  double lean = 0, moved = 0;
  const auto & exit = family.lines.back();
  for (const double s : exit.s)
    lean = std::max(lean, std::atan2(-exit.way(s).real(), exit.way(s).imag()) / deg);
  for (unsigned int i = 0; i < g.across; ++i)
    {
      const std::size_t k = std::min_element(far.begin(), far.end(), [&](Complex a, Complex b) {
                              return std::abs(a - g.at(i, g.up - 1)) < std::abs(b - g.at(i, g.up - 1));
                            }) - far.begin();
      moved = std::max(moved, std::abs(double(k) - i) / 4); // in columns of level 0
    }
  std::printf("  the exit column leans upstream by up to %.1f degrees; columns end up to %.1f columns of level 0 from the existing ones\n", lean, moved);
}

void refusals(const Parallel::Communicator & comm)
{
  const Outline wall({arc(0, -1, -pi / 2)}), whole({arc(0, -1, -2 * pi)});
  const auto good = [&] {
    auto r = request(wall, even(wall.length(), 16), 1e-2, 24, 2);
    r.extension = 2, r.outer.distance = 0.4, r.field.across = 48, r.field.up = 48;
    return r;
  };
  CHECK(generate(comm, good()).levels.size() == 2);
  const auto no = [&](const std::string & part, const std::function<void(Request &)> & change) {
    auto r = good();
    change(r);
    return refuses([&] { generate(comm, r); }, part);
  };
  CHECK(no("needs an extension", [](Request & r) { r.extension = 0; }));
  CHECK(no("takes no extension", [&](Request & r) { r.wall = whole, r.nodes = even(whole.length(), 16); }));
  CHECK(no("by a curve or by a distance", [](Request & r) { r.outer.distance = 0; }));
  CHECK(no("by a curve or by a distance", [&](Request & r) { r.outer.curve = whole; }));
  CHECK(no("at most 1", [](Request & r) { r.outer.level = 1.1; }));
  CHECK(no("go up from 0", [](Request & r) { std::swap(r.nodes[3], r.nodes[4]); }));
  CHECK(no("go up from 0", [](Request & r) { r.nodes.pop_back(); }));
  CHECK(no("must halve", [](Request & r) { r.levels = 6; }));
  CHECK(no("must halve", [](Request & r) { r.named = 1, r.layers = 25; }));
  CHECK(no("at arc length", [](Request & r) { r.layers = 8; }));
  CHECK(no("differ by a factor", [](Request & r) { r.first = [](double s) { return s < 0.5 ? 1e-2 : 1.3e-2; }; }));
  // the ratio allowed is the named level's: the next finer has its square root, 1.054 of 1.11
  const auto jagged = [&](double by) {
    return [&, by](Request & r) { r.first = [&, by](double s) { return std::lround(s / wall.length() * 16) % 2 ? 1e-2 * by : 1e-2; }; };
  };
  CHECK(no("differ by a factor", jagged(1.08)) && !no("", jagged(1.05)));
  CHECK(no("first cell's height", [](Request & r) { r.first = nullptr; }));
  CHECK(no("not above 0", [](Request & r) { r.first = [](double) { return 0; }; }));
  const auto cone = double_cone();
  CHECK(no("is not a node", [&](Request & r) { r.wall = cone, r.nodes = even(cone.length(), 16); r.nodes[5] += 0.01; }) ||
        no("is not a node", [&](Request & r) { r.wall = cone, r.nodes = even(cone.length(), 16); }));
  CHECK(no("held", [&](Request & r) {
    r.wall = whole, r.nodes = even(whole.length(), 16), r.extension = 0, r.slide = {20, 0.1, 1.5, 4};
  }));
}

} // namespace

int main(int argc, char ** argv)
{
  return run_tests(argc, argv, {{"concentric circles", concentric},
                                {"smooth shapes", smooth},
                                {"a fine nose", fine_nose},
                                {"a fillet", fillet},
                                {"wall sizes", wall_sizes},
                                {"facing the stream", facing_stream},
                                {"a shock over a corner", shock_corner},
                                {"the axis rule", axis},
                                {"the exit column", lean},
                                {"corners", corners},
                                {"the corner's own line", bisector},
                                {"a pointed tip", tip},
                                {"a mirrored outline", mirrored},
                                {"sliding", sliding},
                                {"targets", targets},
                                {"easing", easing},
                                {"rounding", rounding},
                                {"side numbers", side_numbers},
                                {"an inflow plane", inflow_plane},
                                {"the cylinder", cylinder},
                                {"refusals", refusals}});
}
