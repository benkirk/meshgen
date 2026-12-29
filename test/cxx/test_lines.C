// The outline and its offset, and the tracer alone: on exact fields, in a chart that adds no error of its own. The bars were agreed
// on 2026-12-28, before the code was written.

#include "check.h"
#include "exact.h"
#include "lines.h"
#include "outline.h"
#include "slide.h"

#include <cstdio>

using namespace libMesh;
using meshgen::arc;
using meshgen::Chart;
using meshgen::cross;
using meshgen::curve;
using meshgen::Line;
using meshgen::line;
using meshgen::Outline;
using meshgen::PiecePtr;
using meshgen::Side;

namespace
{

const double deg = pi / 180;
const Complex I(0, 1);

/// Upper half of a double cone with its tip on y = 0: up at 25 degrees, up at 55, and level: a compression and a convex corner
Outline double_cone()
{
  const Complex a = std::polar(1., 25 * deg), b = a + std::polar(1., 55 * deg);
  return Outline({line(0, a), line(a, b), line(b, b + 1.)});
}

void outlines(const Parallel::Communicator &)
{
  const Outline circle({arc(0, -1, -2 * pi)});
  CHECK(circle.kind() == Outline::Kind::closed && circle.joints().empty() && circle.corners().empty());
  CHECK(std::abs(circle.length() - 2 * pi) < 1e-14 && std::abs(circle.at(pi / 2) - I) < 1e-15);
  CHECK(std::abs(circle.outward(pi / 2) - I) < 1e-15 && std::abs(circle.at(pi / 2 + 4 * pi) - I) < 1e-14);
  CHECK(std::abs(circle.curvature(1) + 1) < 1e-15);
  const Outline half({arc(0, -1, -pi / 2), line(I, 2. + I), arc(2, 2. + I, -pi / 2)});
  CHECK(half.kind() == Outline::Kind::half && half.joints().size() == 2 && half.joints()[0].turn == 0 && half.corners().empty());
  CHECK(std::abs(half.nearest(1.3 + 2. * I) - (pi / 2 + 1.3)) < 1e-14 && std::abs(half.nearest(Complex(-3, 0))) < 1e-14);
  CHECK(std::abs(half.at(half.nearest(std::polar(3., 2.5))) - std::polar(1., 2.5)) < 1e-14);

  // corners: the fluid's angles at the tip, the compression corner and the shoulder
  const auto cone = double_cone();
  CHECK(cone.kind() == Outline::Kind::open && cone.corners().size() == 2);
  CHECK(std::abs(cone.corners()[0].angle - 150 * deg) < 1e-14 && std::abs(cone.corners()[1].angle - 235 * deg) < 1e-14);
  const auto body = close_body(cone, 2);
  CHECK(body.kind() == Outline::Kind::half && body.corners().size() == 3);
  CHECK(std::abs(body.corners()[0].angle - 2 * 155 * deg) < 1e-14 && body.corners()[0].at == 0);
  CHECK(std::abs(body.length() - (5 + pi / 2 * cone.at(3).imag())) < 1e-13 && std::abs(body.at(2.5) - cone.at(2.5)) < 1e-15);
  // a rear tip, where the angle is taken on the other side
  const Outline wedge({arc(1, 0, -pi / 2), line(1. + I, 3)});
  CHECK(wedge.corners().size() == 2 && std::abs(wedge.corners()[1].angle - 2 * (pi - std::atan(0.5))) < 1e-14);
  // both ends of a whole body
  const Outline cylinder({line(1.5 - I, 1. - I), arc(1, 1. - I, -pi), line(1. + I, 1.5 + I)});
  const auto closed = close_body(cylinder, 3);
  CHECK(closed.kind() == Outline::Kind::closed && closed.corners().empty() && std::abs(closed.at(0) - (1.5 - I)) < 1e-15);
  CHECK(std::abs(closed.length() - (1 + pi + 6 + pi)) < 1e-13);

  CHECK(refuses([] { Outline({arc(0, -1, pi), arc(0, 1, pi)}); }, "clockwise"));
  CHECK(refuses([] { Outline({line(0, 1), line(2, 3)}); }, "does not end where"));
  CHECK(refuses([&] { close_body(half, 1); }, "open wall"));
  CHECK(refuses([&] { close_body(cone, 0); }, "above 0"));
  CHECK(refuses([&] { close_body(Outline({line(0, 1. + I), line(1. + I, 1.)}), 1); }, "extension"));
  CHECK(refuses([&] { close_body(Outline({line(-I, I), arc(1. + I, I, -pi / 2), line(1. + 2. * I, 2. + 2. * I), arc(2. + 3. * I, 2. + 2. * I, pi / 2)}), 1); },
                "run the same way"));
  CHECK(refuses([&] { close_body(Outline({line(1. - 0.2 * I, -I), line(-I, I), line(I, 1. + 0.2 * I)}), 3); }, "run into each other"));
  // ends that are no mirror images: up a bevel, round a small nose, along a cylinder and up a flare. One end goes on further, the other
  // as asked, the cap meets both without a corner, and the wall's own places stay
  for (const double radius : {0.5, 5e-5})
    {
      const Complex nose(radius, 1 - radius), low = nose + std::polar(radius, -100 * deg), back = low + std::polar(1.5, -10 * deg);
      const Outline flare({line(back, low), arc(nose, low, -170 * deg), line({radius, 1}, {3, 1}), line({3, 1}, Complex(3, 1) + std::polar(4., 30 * deg))});
      const auto round = close_body(flare, 2);
      CHECK(round.kind() == Outline::Kind::closed && round.corners().size() == 1 && std::abs(round.corners()[0].angle - 150 * deg) < 1e-12);
      CHECK(round.pieces().size() == 7 && std::abs(round.pieces()[4]->length() - 2) < 1e-14 && round.pieces()[6]->length() > 2);
      double off = 0;
      for (int k = 0; k <= 100; ++k)
        off = std::max(off, std::abs(round.at(flare.length() * k / 100) - flare.at(flare.length() * k / 100)));
      CHECK(off < 1e-14);
    }
  // ends that part
  const auto wide = close_body(Outline({line(1. - I, -1), line(-1, 1. + I)}), 1);
  CHECK(wide.kind() == Outline::Kind::closed && wide.corners().size() == 1 && std::abs(wide.at(wide.nearest(100.)).imag()) < 1e-12);
  CHECK(refuses([&] { offset(cone, 1); }, "closed body"));
}

/// Splines through points of a circle and of an ellipse: position at the fourth order, and arc length, normal and curvature
void curves(const Parallel::Communicator &)
{
  const auto off = [](int n, bool closed) {
    std::vector<Complex> p;
    for (int k = 0; k <= n - (closed ? 1 : 0); ++k)
      {
        const double t = double(k) / n * (closed ? 2 * pi : pi) + (closed ? 0 : 0.2 * std::sin(2 * pi * k / n));
        p.push_back(k == n ? Complex(1) : k == 0 ? Complex(-1) : std::polar(1., pi - t));
      }
    const Outline o({closed ? meshgen::closed_curve(p) : curve(p, true, true)});
    CHECK(o.joints().empty() && o.corners().empty());
    double e = std::abs(o.length() / (closed ? 2 * pi : pi) - 1);
    for (int k = 0; k <= 997; ++k)
      {
        const double s = o.length() * k / 997;
        e = std::max(e, std::abs(std::abs(o.at(s)) - 1));
        const double d = 1e-5;
        if (k > 0 && k < 997)
          CHECK(std::abs((o.at(s + d) - o.at(s - d)) / (2 * d) - o.along(s)) < 1e-7);
        const double miss = std::abs(o.at(o.nearest(o.at(s) + 0.1 * o.outward(s))) - o.at(s));
        CHECK(miss < 1e-9);
      }
    return e;
  };
  for (const bool closed : {false, true})
    {
      const double a = off(24, closed), b = off(48, closed), c = off(96, closed);
      std::printf("  a circle by a spline, %s: off by %.2e, %.2e, %.2e at 24, 48, 96 points; orders %.2f, %.2f\n",
                  closed ? "whole" : "half ", a, b, c, std::log2(a / b), std::log2(b / c));
      CHECK(std::log2(a / b) > 3.5 && std::log2(b / c) > 3.5);
    }
  // curvature and its change along an ellipse, x = 2 cos t, y = sin t
  std::vector<Complex> p;
  const int n = 400;
  for (int k = 0; k <= n; ++k)
    p.push_back({-2 * std::cos(pi * k / n), k == n ? 0 : std::sin(pi * k / n)});
  const Outline e({curve(p, true, true)});
  const auto k_at = [](Complex z) { return -2 / std::pow(4 * z.imag() * z.imag() + z.real() * z.real() / 4, 1.5); };
  for (const double part : {0.1, 0.3, 0.45, 0.8})
    {
      const double s = part * e.length(), d = 1e-3;
      CHECK(std::abs(e.curvature(s) / k_at(e.at(s)) - 1) < 1e-3);
      CHECK(std::abs(e.bend(s) - (k_at(e.at(s + d)) - k_at(e.at(s - d))) / (2 * d)) < 0.03 * std::abs(e.bend(s)) + 1e-3);
      const auto o = e.pieces()[0]->offset(0.2);
      CHECK(std::abs(o->curvature(o->nearest(e.at(s) + 0.2 * e.outward(s))) - e.curvature(s) / (1 - 0.2 * e.curvature(s))) < 1e-6);
    }
}

/// Every point of the offset at the distance, to 1e-10, by a search that does not use the outline's own
void offsets(const Parallel::Communicator &)
{
  const auto worst = [](const Outline & body, double d) {
    const auto o = offset(body, d);
    double e = 0;
    for (int k = 0; k <= 300; ++k)
      {
        const Complex z = o.at(o.length() * k / 300);
        double least = 1e9, best = 0;
        const auto far = [&](double s) { return std::abs(body.at(s) - z); };
        for (int m = 0; m <= 3000; ++m)
          if (const double s = body.length() * m / 3000; far(s) < least)
            least = far(s), best = s;
        double a = std::max(0., best - body.length() / 3000), b = std::min(body.length(), best + body.length() / 3000);
        for (int m = 0; m < 80; ++m)
          {
            const double p = a + (b - a) * 0.382, q = a + (b - a) * 0.618;
            (far(p) < far(q) ? b : a) = far(p) < far(q) ? q : p;
          }
        e = std::max(e, std::abs(std::min(far((a + b) / 2), least) - d));
      }
    return e;
  };
  const Outline circle({arc(0, -1, -2 * pi)}), half({arc(0, -1, -pi / 2), line(I, 2. + I), arc(2, 2. + I, -pi / 2)});
  const auto body = close_body(double_cone(), 2);
  for (const auto & [name, shape, d] : {std::tuple<const char *, Outline, double>{"circle", circle, 0.4},
                                        {"half a stadium", half, 2},
                                        {"double cone", body, 0.1},
                                        {"double cone", body, 0.8}})
    {
      const double e = worst(shape, d);
      std::printf("  %-15s at %.1f: off by %.1e\n", name, d, e);
      CHECK(e < 1e-10);
    }
  const auto o = offset(body, 0.1);
  CHECK(o.kind() == Outline::Kind::half && std::abs(o.at(0) - Complex(-0.1)) < 1e-14);
  CHECK(o.corners().size() == 1 && std::abs(o.corners()[0].angle - 150 * deg) < 1e-12); // only the compression corner's
  // rounded beyond its corner: smooth, no nearer to the body, and the same curve elsewhere
  const auto smooth = round_off(o, 0.1);
  CHECK(smooth.corners().empty() && smooth.pieces().size() == o.pieces().size() + 1);
  for (int k = 0; k <= 500; ++k)
    {
      const Complex z = smooth.at(smooth.length() * k / 500);
      const double d = std::abs(body.at(body.nearest(z)) - z);
      CHECK(d > 0.1 - 1e-12 && d < 0.105);
      if (std::abs(z - o.at(o.corners()[0].at)) > 0.03)
        CHECK(std::abs(o.at(o.nearest(z)) - z) < 1e-12);
    }
  CHECK(std::abs(offset(circle, 1).length() - 4 * pi) < 1e-13);
  // a slot closes before it is as wide as twice the distance
  const Outline slot({line(0, 2. * I), line(2. * I, 1. + 2. * I), line(1. + 2. * I, 1. + I), line(1. + I, 2. + I), line(2. + I, 2. + 2. * I),
                      line(2. + 2. * I, 3. + 2. * I), line(3. + 2. * I, 3)});
  CHECK(worst(slot, 0.3) < 1e-10);
  CHECK(refuses([&] { offset(slot, 0.7); }, "too large"));
}

/// Straight columns between two exact curves, and the exact field: nothing here is interpolated.
template <class Shape>
struct Exact : Chart
{
  explicit Exact(const Shape & s) : shape(s) {}
  Here here(Real foot, Real up) const override
  {
    // the foot is the parameter t of the shapes, and the heights are even: the tracer alone is on trial
    const double d = 1e-5, f = up / top();
    const auto slope = [&](auto curve) {
      return (8. * (curve(foot + d) - curve(foot - d)) - (curve(foot + 2 * d) - curve(foot - 2 * d))) / (12 * d);
    };
    const Complex low = shape.wall(foot), high = shape.outer(foot);
    Here h;
    h.at = low + (high - low) * f;
    h.rise = (high - low) / top();
    h.across = slope([&](double t) { return shape.wall(t); }) * (1 - f) + slope([&](double t) { return shape.outer(t); }) * f;
    const Complex g = shape.grad(h.at);
    h.along = g / std::abs(g);
    h.phi = shape.phi(h.at);
    return h;
  }
  Real top() const override { return 1; } // so that no layer shortens a step
  const Shape & shape;
};

void tracer(const Parallel::Communicator &)
{
  const auto run = [](const char * name, const auto & shape) {
    const Exact chart(shape);
    for (const double tolerance : {1e-5, 1e-7, 1e-9})
      {
        double off = 0, at_end = 0, arc_length = 0;
        std::size_t points = 0;
        for (const double t : {0.06, 0.2, 0.37, 0.5, 0.71, 0.93})
          {
            Line l;
            trace(chart, t, 0, l, {tolerance, 16});
            points = std::max(points, l.s.size());
            for (const auto z : l.points)
              off = std::max(off, std::abs(shape.across(z, l.points[0]) / shape.grad(z)));
            at_end = std::max(at_end, std::abs(l.field.back() - 1));
            // the length, against the finest trace there is
            Line best;
            trace(chart, t, 0, best, {1e-13, 0.01});
            arc_length = std::max(arc_length, std::abs(l.length() - best.length()));
          }
        std::printf("  %-10s tolerance %.0e: off by %.1e, length by %.1e, %zu points\n", name, tolerance, off, arc_length, points);
        CHECK(off <= 10 * tolerance && arc_length <= 10 * tolerance && at_end < 1e-12);
      }
  };
  run("circles", Circles());
  run("ellipses", Ellipses());
}

/// The wall start: how far the point it gives is off the true line, against its height. The bar is order 2.7.
void leaving_a_wall(const Parallel::Communicator &)
{
  const Ellipses shape;
  std::vector<Complex> p;
  const int n = 20000; // the curvature's own slope is of the first order in their spacing
  for (int k = 0; k <= n; ++k)
    p.push_back(shape.wall(double(k) / n));
  const Outline wall({curve(p, true, true)});
  for (const double part : {0.13, 0.35, 0.7})
    {
      const double s = part * wall.length(), d = 1e-3;
      const auto strength = [&](double at) { return std::abs(shape.grad(wall.at(at))); };
      const double slope = (strength(s + d) - strength(s - d)) / (2 * d);
      double off[4], angle_off[4];
      for (int k = 0; k < 4; ++k)
        {
          Line l;
          const Complex z = leave_wall(wall, s, strength(s), slope, 0.08 / (1 << k), l);
          off[k] = std::abs(shape.across(z, l.points[0]) / shape.grad(z)), angle_off[k] = angle(l.along[1], shape.grad(z));
          CHECK(std::abs(l.field[1] / shape.phi(z) - 1) < 0.01);
        }
      std::printf("  from %.2f of the wall: off by %.1e to %.1e, orders %.2f %.2f; angle orders %.2f %.2f\n", part, off[0], off[3],
                  std::log2(off[1] / off[2]), std::log2(off[2] / off[3]), std::log2(angle_off[1] / angle_off[2]),
                  std::log2(angle_off[2] / angle_off[3]));
      for (int k = 2; k < 4; ++k)
        CHECK(std::log2(off[k - 1] / off[k]) > 2.7 && std::log2(angle_off[k - 1] / angle_off[k]) > 2.7);
    }
}

/// Between a wall and a line's first step off it, with the next points close behind that and a little off: the field still grows evenly
void first_step(const Parallel::Communicator &)
{
  Line l;
  l.add(0, 0, I, 0);
  for (const auto & [s, wrong] : {std::pair<double, double>{1, 0}, {1.037, 2e-4}, {1.056, 2e-4}, {1.1, 2e-4}, {1.3, 2e-4}, {2, 2e-4}, {4, 1e-4}, {9, 0}})
    l.add(s, s * I, I, 0.06 * s * (1 + 0.01 * s) * (1 + wrong));
  double off = 0;
  for (int k = 1; k <= 1000; ++k)
    off = std::max(off, std::abs(l.phi(k * 1e-3) / (0.06 * k * 1e-3 * (1 + 1e-5 * k)) - 1));
  std::printf("  the field below the first step off by %.1e of itself\n", off);
  CHECK(off < 1e-3 && std::abs(l.distance(l.phi(0.03)) - 0.03) < 1e-12);
}

/// The corner's own field on straight walls: the start is the exact line
void leaving_a_corner(const Parallel::Communicator &)
{
  for (const double fluid : {150., 235., 310.})
    {
      // a corner at 0 between two straight walls, the downstream one along x
      const Outline wall({line(-std::polar(1., fluid * deg - pi) * 5., 0), line(0, 5)});
      CHECK(wall.corners().size() == 1 && std::abs(wall.corners()[0].angle - fluid * deg) < 1e-13);
      const auto & c = wall.corners()[0];
      const Corner exact(fluid / 2);
      for (const double from : {1e-3, 0.4, -0.02, -0.9, 0.})
        {
          Line l;
          const Complex to = leave_corner(wall, c, from, 1, l);
          CHECK(std::abs(std::abs(to) - 1) < 1e-12);
          const auto w = [&](Complex z) { return z == Complex(0) ? 0 : std::polar(std::pow(std::abs(z), exact.lam), exact.lam * (std::arg(z) < -1e-9 ? std::arg(z) + 2 * pi : std::arg(z))); };
          const double psi = w(l.points[0]).real();
          double run = 0;
          for (std::size_t k = 0; k < l.s.size(); ++k)
            {
              CHECK(std::abs(w(l.points[k]).real() - psi) < 1e-12);
              CHECK(std::abs(w(l.points[k]).imag() - l.field[k]) < 1e-12);
              if (k > 0)
                {
                  run += std::abs(l.points[k] - l.points[k - 1]);
                  // the direction, by the curve's own middle: where a line bends the chord does not show it
                  const double m = (l.s[k] + l.s[k - 1]) / 2;
                  CHECK(std::abs(w(l.at(m)).real() - psi) < 1e-4 * std::pow(std::abs(l.at(m)), exact.lam));
                }
            }
          CHECK(run <= l.length() * (1 + 1e-12) && run > l.length() * 0.999);
          if (from == 0)
            CHECK(std::abs(to - std::polar(1., fluid * deg / 2)) < 1e-14);
        }
    }
  Line l;
  const Outline wall({line(-5, 0), line(0, 5. * I)});
  CHECK(refuses([&] { leave_corner(wall, wall.corners()[0], 2, 1, l); }, "reach"));
}

/// A field that turns back: the trace says so
void lost(const Parallel::Communicator &)
{
  struct Back : Chart
  {
    Here here(Real foot, Real up) const override
    {
      Here h;
      h.at = Complex(foot, up), h.across = 1, h.rise = I;
      h.along = std::polar(1., pi / 2 - up), h.phi = up;
      return h;
    }
    Real top() const override { return 3; }
  };
  Line l;
  CHECK(refuses([&] { trace(Back(), 0, 0, l, {}); }, "does not lead away"));
  CHECK(l.s.size() > 1 && l.points.back().imag() < pi / 2);
}

/// Sliding on the corner's exact field, the walls graded 100 to 1 into a 30 degree compression corner: A1's case, whose table has
/// 1.74 at height 100 for a cap of 20 degrees
void sliding(const Parallel::Communicator &)
{
  const Corner c(75);
  std::vector<double> x{0};
  double step = 0.01;
  while (x.back() < 40.5)
    x.push_back(x.back() + step), step = std::min(1., step * 1.1);
  while (x.back() >= 40.5)
    x.pop_back();
  for (auto & v : x)
    v *= 40 / x.back();
  const double top = std::pow(300, c.lam);
  std::vector<Line> lines;
  std::vector<double> psi;
  for (const double foot : x)
    {
      Line l;
      psi.push_back(std::pow(foot, c.lam));
      Complex last = foot;
      double s = 0;
      l.add(0, foot, foot > 0 ? I : std::polar(1., c.half), 0);
      for (int k = 0; k <= 900; ++k)
        {
          const Complex z = c.z({psi.back(), std::pow(1e-3 * std::pow(3e5, k / 900.), c.lam)});
          const Complex g = c.grad(z), way = g / std::abs(g);
          const double half = std::arg(way / l.along.back()) / 2;
          s += std::abs(z - last) * (std::abs(half) < 1e-9 ? 1 : half / std::sin(half));
          l.add(s, z, way, c.w(z).imag());
          last = z;
        }
      lines.push_back(l);
    }
  std::vector<const Line *> all;
  for (const auto & l : lines)
    all.push_back(&l);
  const auto uneven = [&](const std::vector<Line> & l, double height) { // widest gap over narrowest, on a level
    double wide = 0, narrow = 1e300;
    const double phi = std::pow(height, c.lam);
    for (std::size_t k = 1; k < l.size(); ++k)
      {
        const double gap = std::abs(l[k].at(l[k].distance(phi)) - l[k - 1].at(l[k - 1].distance(phi)));
        wide = std::max(wide, gap), narrow = std::min(narrow, gap);
      }
    return wide / narrow;
  };
  const auto still = slide(all, psi, top, {0, 1, 1.5, 4});
  CHECK(still.size() == lines.size());
  for (std::size_t k = 0; k < lines.size(); ++k)
    CHECK(still[k].s == lines[k].s && still[k].points == lines[k].points);
  std::printf("  field lines: widest gap over narrowest %.0f, %.0f, %.0f at heights 1, 10, 100\n", uneven(lines, 1), uneven(lines, 10),
              uneven(lines, 100));
  for (const double cap : {1e-7, 10., 20.})
    {
      const auto slid = slide(all, psi, top, {cap, 1, 1.5, 4});
      double tilt = 0, off = 0;
      for (std::size_t k = 0; k < slid.size(); ++k)
        {
          CHECK(slid[k].points[0] == lines[k].points[0]);
          for (std::size_t j = 1; j < slid[k].s.size(); ++j)
            {
              const Complex z = slid[k].points[j];
              if (std::abs(z) < 1e-2)
                continue;
              // the column's own direction, and that of its chord: both against the exact line
              tilt = std::max({tilt, angle(slid[k].along[j], c.grad(z)),
                               angle(z - slid[k].points[j - 1], c.grad((z + slid[k].points[j - 1]) / 2.))});
              off = std::max(off, std::abs(c.w(z).real() - psi[k]) / std::abs(c.grad(z)) / std::abs(z));
              if (k > 0) // in order on the level
                CHECK(c.w(z).real() > c.w(slid[k - 1].at(slid[k - 1].distance(slid[k].field[j]))).real());
            }
        }
      std::printf("  cap %.4g: largest tilt %.3f; ratio %.0f, %.1f, %.2f; most moved, of its distance from the corner, %.1e\n", cap, tilt,
                  uneven(slid, 1), uneven(slid, 10), uneven(slid, 100), off);
      CHECK(tilt <= cap + 0.2);
      if (cap < 1)
        CHECK(off < 1e-6);
      if (cap == 20)
        CHECK(uneven(slid, 100) <= 2);
    }
  // held columns stay
  std::vector<double> share(psi.size(), 1);
  for (std::size_t k = 0; k < 20; ++k)
    share[k] = 0;
  const auto part = slide(all, psi, top, {20, 1, 1.5, 4}, share);
  CHECK(std::abs(part[10].at(100) - lines[10].at(100)) < 1e-4 && std::abs(part[40].at(100) - lines[40].at(100)) > 1);
  CHECK(refuses([&] { slide(all, psi, top, {20, 0, 1.5, 4}); }, "start above 0"));
}

/// A wall made a body with its mirror image about the plane it starts on: a wedge behind a stretch of axis, and one with a curve in it
void mirror_bodies(const Parallel::Communicator &)
{
  const Complex start = -0.3 + 0.2 * I, tip = 0.2 * I, top = tip + std::polar(1., 25 * pi / 180);
  std::vector<Complex> p;
  for (int k = 0; k <= 40; ++k)
    p.push_back(start + 2. * k / 40. + I * 0.3 * std::pow(k / 40., 2));
  for (const auto & wall : {Outline({line(start, tip), line(tip, top), line(top, top + 1.)}), Outline({meshgen::curve(p)})})
    {
      const auto body = meshgen::mirror_body(wall, 1.5);
      const double all = body.length();
      CHECK(body.kind() == Outline::Kind::closed);
      double off = 0, way = 0, bent = 0, kept = 0, turned = 0, low = 1;
      for (int k = 0; k < 4000; ++k)
        {
          const double s = all * (k + 0.5) / 4000;
          const Complex z = body.at(s), m = body.at(all - s);
          off = std::max(off, std::abs(m - Complex(2 * start.real() - z.real(), z.imag())));
          way = std::max(way, std::abs(body.along(all - s) - std::conj(body.along(s))));
          bent = std::max({bent, std::abs(body.curvature(all - s) - body.curvature(s)), std::abs(body.bend(all - s) + body.bend(s))});
          CHECK(std::abs(body.at(body.nearest(z)) - z) < 1e-9);
          const double h = 1e-6 * all;
          if (s + h < all)
            turned = std::max(turned, std::abs((body.at(s + h) - body.at(s - h)) / (2 * h) - body.along(s)));
          if (s < wall.length())
            kept = std::max(kept, std::abs(z - wall.at(s)));
          low = std::min(low, z.imag());
        }
      CHECK(off < 1e-12 && way < 1e-12 && bent < 1e-9 && kept < 1e-13 && turned < 1e-3);
      CHECK(std::abs(low - (start.imag() - 1.5)) < 1e-3); // it passes below its start by the extension
      const auto around = meshgen::offset(body, 0.4);
      double near = 1, far = 0;
      for (int k = 0; k < 2000; ++k)
        {
          const Complex z = around.at(around.length() * k / 2000);
          const double d = std::abs(z - body.at(body.nearest(z)));
          near = std::min(near, d), far = std::max(far, d);
        }
      CHECK(std::abs(near - 0.4) < 1e-9 && far < 0.4 * 1.2); // farther only over the compression corners
    }
  CHECK(refuses([&] { meshgen::mirror_body(Outline({arc(0, -1, -2 * pi)}), 1); }, "no start"));
  CHECK(refuses([&] { meshgen::mirror_body(Outline({line(I, 1. + I)}), 0); }, "above 0"));
  CHECK(refuses([&] { meshgen::mirror_body(Outline({line(I, -1. + I)}), 1); }, "run away"));
}

// Where a wall is at an x: against the arc lengths that a cone's angles, a circle's angle and a spline's own points give
void places_by_x(const libMesh::Parallel::Communicator &)
{
  // a cylinder with a flare behind it and a bevel below, round a nose: the first is at each x twice
  const double R = 0.1;
  const Complex middle(R, 1 - R), low = middle + std::polar(R, -100 * deg), corner(3, 1);
  const Outline flare({line(low + std::polar(2., -10 * deg), low), arc(middle, low, -170 * deg), line({R, 1}, corner), line(corner, corner + std::polar(4., 30 * deg))});
  // the round turns by 170 degrees, and is foremost after 80 of them
  const double nose = 2 + R * 80 * deg, edge = 2 + R * 170 * deg, turn = edge + 3 - R, all = flare.length();
  CHECK(std::abs(flare.at_x(2, nose, all) - (edge + 2 - R)) < 1e-14 * all);
  CHECK(std::abs(flare.at_x(5, nose, all) - (turn + 2 / std::cos(30 * deg))) < 1e-14 * all);
  CHECK(std::abs(flare.at_x(5) - (turn + 2 / std::cos(30 * deg))) < 1e-14 * all); // the bevel does not reach so far
  CHECK(std::abs(flare.at_x(1, 0, nose) - (2 - (1 - low.real()) / std::cos(10 * deg))) < 1e-14 * all);
  CHECK(std::abs(flare.at_x(R / 2, nose, all) - (nose + R * 60 * deg)) < 1e-14 * all); // on the round
  CHECK(std::abs(flare.at_x(R / 2, 0, nose) - (nose - R * 60 * deg)) < 1e-14 * all);
  CHECK(std::abs(flare.at_x(3) - turn) < 1e-14 * all && std::abs(flare.at_x(flare.at(all).real()) - all) < 1e-14 * all); // a joint, and the end
  CHECK(std::abs(flare.at_x(0) - nose) < 1e-7); // where it turns back: once, not twice. x is level there, so s is known to the root of round-off
  CHECK(refuses([&] { flare.at_x(1); }, "more than once at x = 1.0"));
  CHECK(refuses([&] { flare.at_x(-0.01); }, "nowhere at"));
  CHECK(refuses([&] { flare.at_x(5, 0, nose); }, "nowhere at"));
  CHECK(refuses([&] { flare.at_x(1, nose, all + 1); }, "between two arc lengths"));
  // an upright wall
  const Outline step({line(0, 1), line(1, 1. + I), line(1. + I, 2. + I)});
  CHECK(std::abs(step.at_x(0.25) - 0.25) < 1e-15 && std::abs(step.at_x(1.25) - 2.25) < 1e-15);
  CHECK(refuses([&] { step.at_x(1); }, "upright at"));
  // a whole circle's start is its end
  const Outline circle({arc(0, -1, -2 * pi)});
  CHECK(std::abs(circle.at_x(-1)) < 1e-14 && refuses([&] { circle.at_x(0); }, "more than once"));
  // a spline: at_x undoes at
  std::vector<Complex> p;
  for (int k = 0; k <= 40; ++k)
    p.push_back(std::polar(1., pi - pi / 2 * k / 40) * 2. + std::pow(k / 40., 2));
  const Outline smooth({curve(p, true)});
  double worst = 0;
  for (int k = 1; k < 1000; ++k)
    worst = std::max(worst, std::abs(smooth.at_x(smooth.at(smooth.length() * k / 1000).real()) - smooth.length() * k / 1000));
  std::cout << "  a spline's places by x, off by at most " << worst << std::endl;
  CHECK(worst < 1e-12);
}

} // namespace

int main(int argc, char ** argv)
{
  return run_tests(argc, argv, {{"outlines", outlines},
                                {"places by x", places_by_x},
                                {"curves through points", curves},
                                {"a body and its mirror image", mirror_bodies},
                                {"the curve at a distance", offsets},
                                {"the tracer on exact fields", tracer},
                                {"leaving a wall", leaving_a_wall},
                                {"the first step off a wall", first_step},
                                {"leaving a corner", leaving_a_corner},
                                {"a trace that is lost", lost},
                                {"sliding at a corner", sliding}});
}
