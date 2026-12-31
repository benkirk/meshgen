#include "march.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <sstream>
#include <stdexcept>

namespace meshgen
{

using libMesh::Point;
using libMesh::Real;

namespace
{

using Weights = std::array<Real, 4>;
Weights weights(Real u, Real v) { return {(1 - u) * (1 - v), u * (1 - v), u * v, (1 - u) * v}; }
Weights by_u(Real v) { return {v - 1, 1 - v, v, -v}; }
Weights by_v(Real u) { return {u - 1, -u, u, 1 - u}; }

constexpr Real on_edge = 1e-12; // how far past its quad's edge a column may be, in u or v, and still be on it

/// How far (u, v) is past an edge of the quad, at most, and past which. Below 0 inside.
std::pair<Real, unsigned int> past(Real u, Real v)
{
  const Real by[4] = {-v, u - 1, v - 1, -u};
  const unsigned int e = std::max_element(by, by + 4) - by;
  return {by[e], e};
}

/// One layer of the shell over one quad, and a sideways velocity: how a column moves in it.
class Cell
{
public:
  using State = std::array<Real, 3>; ///< u, v and the arc length

  struct Here
  {
    Point at, along; ///< the point, and the field's direction, a unit vector
    Point heading;   ///< the column's own: they differ by the sideways velocity
    Real phi;
    State rate;      ///< by w, the height in the layer from 0 to 1
  };

  Cell(const ShellField & field, std::size_t quad, unsigned int layer, const Point & sideways) : sideways(sideways)
  {
    for (unsigned int a = 0; a < 4; ++a)
      for (unsigned int k = 0; k < 2; ++k)
        {
          const auto n = field.shell.node(field.shell.quads[quad][a], layer + k);
          x[k][a] = field.shell.points[n], d[k][a] = field.direction[n], f[k][a] = field.phi[n];
        }
  }

  Here here(Real u, Real v, Real w) const
  {
    const auto by = weights(u, v), du = by_u(v), dv = by_v(u);
    Here h{};
    Point xu, xv, xw;
    for (unsigned int a = 0; a < 4; ++a)
      {
        const Point m = x[0][a] * (1 - w) + x[1][a] * w;
        h.at += m * by[a], xu += m * du[a], xv += m * dv[a], xw += (x[1][a] - x[0][a]) * by[a];
        h.along += (d[0][a] * (1 - w) + d[1][a] * w) * by[a];
        h.phi += (f[0][a] * (1 - w) + f[1][a] * w) * by[a];
      }
    h.along = h.along.unit();
    const Point go = h.along + sideways - h.along * (sideways * h.along), up = xu.cross(xv);
    // the angle between the column and the layer: at a tenth of a degree there is no going on
    const Real climb = up * go;
    if (!(climb > 2e-3 * up.norm() * go.norm()))
      {
        std::ostringstream text;
        text << "the march stopped at (" << h.at(0) << ", " << h.at(1) << ", " << h.at(2)
             << "): " << (std::isfinite(climb) ? "a column does not lead away from the body here" : "the field has no direction here");
        throw std::runtime_error(text.str());
      }
    // go is in proportion to u' xu + v' xv + xw, a prime being a derivative by w
    const Real speed = up * xw / climb; // the length of path for each w, as |go| takes it
    h.rate = {xv.cross(xw) * go / climb, xw.cross(xu) * go / climb, speed * go.norm()};
    h.heading = go.unit();
    return h;
  }

  /// From w on by h, by the classical method of fourth order.
  State step(const State & y, Real w, Real h) const
  {
    const auto rate = [&](const State & k, Real by) { return here(y[0] + by * k[0], y[1] + by * k[1], w + by).rate; };
    const State a = rate({}, 0), b = rate(a, h / 2), c = rate(b, h / 2), e = rate(c, h);
    State z;
    for (unsigned int i = 0; i < 3; ++i)
      z[i] = y[i] + h / 6 * (a[i] + 2 * b[i] + 2 * c[i] + e[i]);
    return z;
  }

private:
  Point x[2][4], d[2][4], sideways;
  Real f[2][4];
};

} // namespace

Point at(const Volume & shell, const Place & p)
{
  const unsigned int j = std::min<Real>(std::floor(p.up), shell.up - 2);
  const Real w = p.up - j;
  const auto by = weights(p.u, p.v);
  Point x;
  for (unsigned int a = 0; a < 4; ++a)
    x += (shell.at(shell.quads.at(p.quad)[a], j) * (1 - w) + shell.at(shell.quads[p.quad][a], j + 1) * w) * by[a];
  return x;
}

Place over_edge(const std::vector<std::array<Across, 4>> & across, const Place & p, unsigned int edge)
{
  // how far along the edge, in the quad's own sense; the other quad goes along it the other way
  const Real along[4] = {p.u, p.v, 1 - p.u, 1 - p.v}, back = std::clamp(1 - along[edge], Real(0), Real(1));
  const auto [quad, e] = across.at(p.quad)[edge];
  Place q{quad, 0, 0, p.up};
  switch (e)
    {
    case 0:
      q.u = back;
      break;
    case 1:
      q.u = 1, q.v = back;
      break;
    case 2:
      q.u = 1 - back, q.v = 1;
      break;
    default:
      q.v = 1 - back;
    }
  return q;
}

Marched march(const ShellField & field, const Marching & how)
{
  const auto & shell = field.shell;
  const std::size_t n = shell.columns;
  if (how.steps < 1)
    throw std::invalid_argument("a march takes one step or more from layer to layer");
  Marched out;
  out.columns.resize(n);
  Front now;
  now.places.resize(n), now.points.resize(n), now.along.resize(n), now.phi.resize(n), now.gone.resize(n);
  std::vector<bool> known(n);
  for (std::size_t q = 0; q < shell.quads.size(); ++q)
    for (unsigned int a = 0; a < 4; ++a)
      if (const auto i = shell.quads[q][a]; !known[i])
        known[i] = true, now.places[i] = {q, Real(a == 1 || a == 2), Real(a >= 2), 0};
  const auto keep = [&](std::size_t i, const Cell::Here & here) {
    now.points[i] = here.at, now.along[i] = here.along, now.phi[i] = here.phi;
    out.columns[i].add(now.gone[i], here.at, here.heading, here.phi);
    out.columns[i].places.push_back(now.places[i]);
  };
  for (std::size_t i = 0; i < n; ++i)
    {
      if (!known[i])
        throw std::invalid_argument("the wall's node " + std::to_string(i) + " is of no quad");
      keep(i, Cell(field, now.places[i].quad, 0, Point()).here(now.places[i].u, now.places[i].v, 0));
      now.points[i] = out.columns[i].points[0] = shell.at(i, 0); // to the bit
    }

  const Real whole = Real(1) / how.steps;
  std::vector<Point> sideways(n);
  for (unsigned int layer = 0; layer + 1 < shell.up; ++layer)
    for (unsigned int part = 0; part < how.steps; ++part)
      {
        const Real from = part * whole, to = part + 1 == how.steps ? 1 : (part + 1) * whole;
        now.up = layer + from;
        if (how.sideways)
          if (sideways = how.sideways(now, layer + to); sideways.size() != n)
            throw std::invalid_argument("a sideways velocity is one vector for each column");
        for (std::size_t i = 0; i < n; ++i)
          {
            Place p = now.places[i];
            Real w = from;
            for (int turn = 0;; ++turn)
              {
                const Cell cell(field, p.quad, layer, sideways[i]);
                const Cell::State y{p.u, p.v, now.gone[i]};
                const auto end = cell.step(y, w, to - w);
                if (past(end[0], end[1]).first <= on_edge)
                  {
                    p.u = end[0], p.v = end[1], p.up = layer + to, now.gone[i] = end[2];
                    now.places[i] = p;
                    keep(i, cell.here(p.u, p.v, to));
                    break;
                  }
                if (turn == 100)
                  throw std::runtime_error("the march lost the column of the wall's node " + std::to_string(i) + " at a quad's edge, in layer " + std::to_string(layer));
                // the longest step that stays in the quad ends on its edge
                Real in = 0, over = to - w;
                for (int half = 0; half < 60; ++half)
                  {
                    const Real middle = (in + over) / 2;
                    if (middle == in || middle == over)
                      break;
                    const auto z = cell.step(y, w, middle);
                    (past(z[0], z[1]).first > on_edge ? over : in) = middle;
                  }
                const auto z = cell.step(y, w, over);
                p.u = z[0], p.v = z[1], p.up = layer + w + over, now.gone[i] = z[2], w += over;
                p = over_edge(field.across, p, past(z[0], z[1]).second);
                ++out.crossings;
              }
          }
      }
  return out;
}

} // namespace meshgen
