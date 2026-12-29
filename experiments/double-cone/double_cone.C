// double_cone CASE [DIRECTORY|-] [tilt|straight] [levels to write]: meshes of the 25/55 degree double cone by a case file: with a sharp tip behind
// a short inflow block, with a sharp tip and no block, or with a round nose. x is from the sharp tip for all of them, so that one body
// lies on the other. Lengths there are in mm, first cells in um; the meshes are in metres. See REPORT.md and docs/PLAN.md, decision 28.

#include "../case_file.h"
#include "competitors.h"
#include "faults.h"
#include "generator.h"
#include "interpolate.h"
#include "mesh_file.h"

#include "libmesh/libmesh.h"
#include "libmesh/replicated_mesh.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iostream>

using namespace meshgen;

namespace
{

const double deg = std::acos(-1.) / 180;

/// The front's radius by the distance behind its foremost point: through the measured points, and on along the last slope. By the root
/// of that distance where the nose is round, so that the front is round there too.
class Front
{
public:
  Front(const std::vector<std::vector<double>> & points, double start, bool round) : root(round)
  {
    std::vector<double> t{0}, r{0};
    for (const auto & p : points)
      t.push_back(root ? std::sqrt(p[0] - start) : p[0] - start), r.push_back(p[1]);
    if (t.size() < 4)
      throw std::runtime_error("the front takes three points or more");
    last = points.back()[0] - start, high = r.back();
    slope = (high - points[points.size() - 3][1]) / (points.back()[0] - points[points.size() - 3][0]);
    curve = steady(t, r);
  }
  double operator()(double x) const { return x <= 0 ? 0 : x > last ? high + slope * (x - last) : curve(root ? std::sqrt(x) : x); }

private:
  bool root;
  double last, high, slope;
  Cubic<double> curve;
};

/// A curve from x = `from` to `to`, its points closest at the start
template <class F>
Outline drawn(const F & r, double from, double to, bool on_axis)
{
  std::vector<Complex> z;
  for (int k = 0; k <= 400; ++k)
    {
      const double x = (to - from) * std::pow(k / 400., 2);
      z.push_back({from + x, r(x)});
    }
  return Outline({curve(z, on_axis)});
}

/// Places from 0 to `length`, `first` apart at the start and `last` at the end, a whole number of `whole` spacings, growing by less than
/// exp(rate) a spacing
std::vector<double> between(double length, double first, double last, double rate, unsigned int whole)
{
  const int parts = 20000;
  std::vector<double> s(parts + 1), count(parts + 1);
  for (int k = 0; k <= parts; ++k) // closest at the start
    s[k] = length * std::pow(double(k) / parts, 2);
  const auto fill = [&](double g) {
    const auto size = [&](double x) { return std::min(first + g * x, last + g * (length - x)); };
    for (int k = 1; k <= parts; ++k)
      count[k] = count[k - 1] + (s[k] - s[k - 1]) / size((s[k] + s[k - 1]) / 2);
    return count.back();
  };
  const unsigned int n = whole * static_cast<unsigned int>(std::ceil(fill(rate) / whole));
  double low = 0, high = rate;
  for (int turn = 0; turn < 50; ++turn)
    (fill((low + high) / 2) > n ? low : high) = (low + high) / 2;
  fill(high);
  std::vector<double> out{0};
  for (unsigned int c = 1; c < n; ++c)
    {
      const double want = count.back() * c / n;
      const auto k = std::lower_bound(count.begin(), count.end(), want) - count.begin();
      out.push_back(s[k - 1] + (s[k] - s[k - 1]) * (want - count[k - 1]) / (count[k] - count[k - 1]));
    }
  out.push_back(length);
  return out;
}

} // namespace

int main(int argc, char ** argv)
{
  int one = 1;
  libMesh::LibMeshInit init(one, argv);
  if (argc < 2)
    {
      std::cerr << "usage: double_cone CASE [DIRECTORY|-] [tilt|straight] [levels to write]\n";
      return 2;
    }
  try
    {
      const Case given(argv[1]);
      const std::string where = argc > 2 ? argv[2] : "-";
      const bool straight = argc > 3 && std::string(argv[3]) == "straight"; // straight columns in place of the field's lines, to compare
      const double tilt = straight ? 0 : argc > 3 ? std::stod(argv[3]) : 10;
      const int written = argc > 4 ? std::stoi(argv[4]) : 3;

      // the body: Knight and Mortazavi, CCD 2018-1, figures 9 and 10
      const Complex corner(92.08, 42.94), shoulder(153.69, 130.925), end = shoulder + given.one("end");
      const double R = given.one("nose"), block = given.one("block", 0) > 0 ? given.one("ahead") : 0;
      if (R < 0 || (R > 0 && block > 0))
        throw std::runtime_error("the tip is round, or sharp, or sharp behind a block");
      std::vector<PiecePtr> pieces;
      double nose = 0, arcs = 0;
      if (R > 0)
        {
          const Complex centre(R / std::sin(25 * deg), 0);
          nose = centre.real() - R, arcs = R * 65 * deg;
          pieces = {arc(centre, nose, -65 * deg), line(centre + std::polar(R, 115 * deg), corner)};
        }
      else if (block > 0)
        pieces = {line(-block, 0), line(0, corner)};
      else
        pieces = {line(0, corner)};
      pieces.insert(pieces.end(), {line(corner, shoulder), line(shoulder, end)});
      const Outline wall(pieces);
      const double tip = block, compression = tip + arcs + std::abs(corner - (R > 0 ? pieces[1]->at(0) : Complex(0)));
      const auto along = [&](double x) {
        return x < corner.real() ? compression - (corner.real() - x) / std::cos(25 * deg) : compression + (x - corner.real()) / std::cos(55 * deg);
      };

      const unsigned int levels = 3, fine = 1u << (levels - 1);
      const double growth = 1.10, small = given.one("tip", 5) * 1e-3; // the spacing at a sharp tip on level 0
      std::vector<WallSize> sizes{R > 0 ? WallSize{0, arcs / given.one("round", 12) / fine * 0.999, arcs} : WallSize{tip, small / fine, 0}};
      // Behind a block the cells at the tip may be asked to be about as high as they are long: their length, for so far to each side, and the
      // largest on the axis. The bare tip keeps its own, `tip`, and has the block's nodes from 1 mm on
      const bool square = given.rows.count("square");
      if (square && R > 0)
        throw std::runtime_error("square cells at the tip are for a sharp one");
      if (square)
        {
          const auto q = given.all("square", 3)[0];
          const double half = given.one("ahead") / 2; // for the bare tip too, whose nodes past 1 mm are cut from the same list
          sizes = {{tip, q[0] * 1e-3 / fine, q[1]}, {tip - half, q[2] * 1e-3 / fine, half}};
        }
      if (given.rows.count("shoulder"))
        sizes.push_back({along(shoulder.real()), given.one("shoulder") / fine, 0});
      for (const char * name : {"separation", "reattachment"})
        if (given.rows.count(name))
          for (const auto & p : given.all(name, 3)) // x, spacing on level 0, for so far to each side
            sizes.push_back({along(p[0]), p[1] / fine, p[2]});
      Request r{wall};
      const auto spaced = [&](const Outline & w) { return wall_nodes(w, given.one("largest") / fine, given.one("corner") / fine, std::pow(growth, 1. / fine), fine, 0, sizes); };
      if (R > 0 || block > 0)
        r.nodes = spaced(wall);
      else // the nodes that the body has behind a block, so that the two meshes of a sharp tip share them
        {
          const double off = given.one("ahead");
          for (auto & s : sizes)
            s.at += off;
          for (const double s : spaced(Outline({line(-off, 0), line(0, corner), line(corner, shoulder), line(shoulder, end)})))
            if (s > off * (1 - 1e-12))
              r.nodes.push_back(s - off);
          if (square)
            {
              std::size_t k = 0;
              while (r.nodes[k] < 1)
                k += fine;
              auto own = between(r.nodes[k], small / fine, r.nodes[k + 1] - r.nodes[k], std::log(growth) / fine, fine);
              own.insert(own.end(), r.nodes.begin() + k + 1, r.nodes.end());
              r.nodes = own;
            }
          r.nodes.front() = 0, r.nodes.back() = wall.length();
        }
      r.extension = 60, r.inflow = block > 0;

      // the front, and the outer boundary outside it. Ahead of a sharp tip the front is held off the axis: the shock starts at the tip,
      // and layers can not follow it into a point
      const double standoff = given.one("standoff"), start = nose - standoff, ahead = given.one("ahead");
      std::vector<double> margin_x, margins; // one number, or rows of x and the margin there
      for (const auto & m : given.any("margin"))
        if (m.size() == 2)
          margin_x.push_back(m[0]), margins.push_back(m[1]);
        else
          margin_x = {0}, margins = {given.one("margin")};
      const auto wide = [&, by = stations(margin_x, margins)](double x) { return 1 + by(start + x); }; // by the distance from the front's start
      const Front front(given.all("front", 2), start, R > 0);
      const double to = end.real() - 1;
      if (R > 0)
        {
          const double round = given.one("radius");
          r.outer.curve = close_body(drawn([&](double x) { return std::sqrt(2 * round * x + std::pow(wide(x) * front(x), 2)); }, nose - ahead, to, true), 90);
          r.shock = ToShock{drawn(front, start, to + 60, true), 0, 0};
        }
      else
        {
          // One line for both sharp tips, so that the tip is all that differs. Behind the block it leaves the inflow plane at `less` of the
          // front's slope and has all of it a little behind the tip. Without the block it is brought round to the axis within a few `near`
          const double high = given.one("height"), less = 0.4, near = 0.3 * ahead;
          const auto soft = [](double u) { return u > 40 ? u : std::log1p(std::exp(u)); };
          const auto line = [&](double x) { // by the distance from the plane. A front is steep and round just at the tip: its slope is taken from `ahead` on
            const double eased = ahead + less * x + (1 - less) * ahead / 2 * (soft(2 * (x - ahead) / ahead) - soft(-2));
            return high + wide(eased) * (front(eased) - front(ahead));
          };
          const auto held = [&](double x) { return std::hypot(high / 2, front(x)); }; // by the distance from the front's start
          const auto closed = [](double x, double by) { return std::sqrt(-std::expm1(-x / by)); };
          if (block > 0)
            {
              r.outer.curve = mirror_body(drawn(line, -ahead, to, false), 110);
              r.shock = ToShock{mirror_body(drawn([&](double x) { return held(x - ahead + standoff); }, -ahead, to + 20, false), 85), 0, 0};
            }
          else
            {
              r.outer.curve = close_body(drawn([&](double x) { return line(x) * closed(x, near); }, -ahead, to, true), 90);
              r.shock = ToShock{drawn([&](double x) { return held(x - ahead / 2 + standoff) * closed(x, near); }, -ahead / 2, to + 60, true), 0, 0};
            }
        }
      r.shock->size = given.one("across"), r.shock->cells = given.one("cells");

      std::vector<double> places, cells; // the first cells, by the distance along the wall from the tip or the nose
      for (const auto & c : given.all("first", 2))
        places.push_back(tip + c[0]), cells.push_back(c[1] * 1e-3);
      r.first = stations(places, cells);
      r.levels = levels, r.named = 0, r.growth = 1.15, r.layers = given.one("layers");
      if (tilt > 0)
        r.slide = {tilt, R > 0 ? R : 10 * small, 1.5, 4};
      if (straight && block > 0)
        throw std::runtime_error("straight columns are for a body without a block");
      if (straight)
        r.given = straight_lines(wall, outer_surface(r), r.nodes);
      const auto family = generate(init.comm(), r);

      const auto sides = given.all("sides", 4)[0]; // the solver's numbers: wall, inflow, exit, axis
      const auto id = [&](int k) { return static_cast<libMesh::boundary_id_type>(sides[k]); };
      const auto stream = given.all("stream", 2)[0]; // Mach number, and degrees up from x
      const double mach = std::asin(1 / stream[0]) / deg;
      std::printf("%s: Mach %.2f, nose %.3f mm, block %.2f mm, %s by up to %.0f degrees\n", argv[1], stream[0], R, block, straight ? "straight columns, slid" : "slid", tilt);
      std::printf("level     cells   faults   scaled Jacobian   skew   growth up   along   ahead of the tip   at the tip: length/height, least angle   boundary faces the stream by, at x   kink over the corner\n");
      for (unsigned int l = 0; l < levels; ++l)
        {
          const auto & g = family.levels[l];
          const auto m = measure(g);
          const auto at = [&](unsigned int i) { return r.nodes[std::size_t(i) << (levels - 1 - l)]; };
          unsigned int before = 0; // so many cells ahead of the tip
          while (at(before) < tip * (1 - 1e-12))
            ++before;
          Grid metres = g;
          for (auto & p : metres.points)
            p *= 1e-3;
          libMesh::ReplicatedMesh mesh(init.comm());
          SideNumbers numbers{id(0), id(1), block > 0 ? id(1) : id(3), id(2)};
          numbers.axis = id(3), numbers.ahead = before;
          metres.fill(mesh, libMesh::QUAD4, numbers);
          const auto report = look_over(mesh);
          double ratio = 1, kink = 0, least = 90;
          for (unsigned int i = 1; i + 1 < g.across; ++i)
            {
              const double a = at(i) - at(i - 1), b = at(i + 1) - at(i);
              ratio = std::max({ratio, a / b, b / a});
              for (unsigned int j = 1; j + 1 < g.up; ++j)
                if (std::abs(at(i) - compression) < 20 && std::abs(g.at(i, j) - g.at(i, 0)) > 1.5)
                  kink = std::max(kink, std::abs(std::arg((g.at(i + 1, j) - g.at(i, j)) / (g.at(i, j) - g.at(i - 1, j)))) / deg);
            }
          for (unsigned int i = 0; i + 1 < g.across; ++i) // within 0.1 of the tip or the nose
            for (unsigned int j = 0; j + 1 < g.up && std::abs(g.at(i, j) - nose) < 0.1; ++j)
              {
                const Complex q[4] = {g.at(i, j), g.at(i + 1, j), g.at(i + 1, j + 1), g.at(i, j + 1)};
                for (int k = 0; k < 4; ++k)
                  least = std::min(least, std::asin(std::min(1., cross(q[(k + 1) % 4] - q[k], q[(k + 3) % 4] - q[k]) / std::abs(q[(k + 1) % 4] - q[k]) / std::abs(q[(k + 3) % 4] - q[k]))) / deg);
              }
          const auto f = facing(g, std::polar(1., stream[1] * deg));
          std::printf("%5u %5ux%-4u %7zu %14.3f %10.1f %10.4f %8.4f %14u %22.1f, %12.1f %24.2f, %7.1f %22.1f\n", l, g.across - 1, g.up - 1, report.faults.size(),
                      m.scaled_jacobian, m.skew, m.growth, ratio, before, (at(before + 1) - at(before)) / std::abs(g.at(before, 1) - g.at(before, 0)), least, f.least,
                      g.at(f.column, g.up - 1).real(), kink);
          if (f.least < std::max(6., mach))
            throw std::runtime_error("the outer boundary does not face the stream by 6 degrees and the Mach angle");
          if (!report.faults.empty())
            throw std::runtime_error("the mesh has faults and is not written");
          if (where != "-" && int(l) < written)
            write_mesh(mesh, where + "/cone.L" + std::to_string(l) + ".exo");
        }
      return 0;
    }
  catch (const std::exception & e)
    {
      std::cerr << "double_cone: " << e.what() << "\n";
      return 2;
    }
}
