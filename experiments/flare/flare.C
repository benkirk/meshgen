// flare CASE [DIRECTORY|-] [tilt] [levels to write]: meshes of the hollow cylinder-flare with a fillet at its leading edge, by a case file
// that holds the stream, the front, the first cells and where the flow separates and reattaches. Lengths there are in mm, first cells in
// um; the meshes are in metres. Nothing about a stream is built in here. See REPORT.md and docs/PLAN.md, decisions 24 to 27.

#include "faults.h"
#include "generator.h"
#include "mesh_file.h"

#include "libmesh/libmesh.h"
#include "libmesh/replicated_mesh.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>

using namespace meshgen;

namespace
{

const double pi = std::acos(-1.), deg = pi / 180;

/// Lines of a name and numbers; a name may come again, and its rows are kept in order. # starts a comment.
struct Case
{
  std::map<std::string, std::vector<std::vector<double>>> rows;
  explicit Case(const std::string & name)
  {
    std::ifstream file(name);
    if (!file)
      throw std::runtime_error("no case file " + name);
    for (std::string text; std::getline(file, text);)
      {
        std::istringstream in(text.substr(0, text.find('#')));
        std::string key;
        if (!(in >> key))
          continue;
        std::vector<double> row;
        for (double v; in >> v;)
          row.push_back(v);
        rows[key].push_back(row);
      }
  }
  const std::vector<std::vector<double>> & any(const std::string & key) const
  {
    const auto found = rows.find(key);
    if (found == rows.end())
      throw std::runtime_error("the case file has no " + key);
    return found->second;
  }
  const std::vector<std::vector<double>> & all(const std::string & key, std::size_t width) const
  {
    const auto & found = any(key);
    for (const auto & r : found)
      if (r.size() != width)
        throw std::runtime_error("the case file's " + key + " takes " + std::to_string(width) + " numbers");
    return found;
  }
  double one(const std::string & key) const { return all(key, 1)[0][0]; }
  double one(const std::string & key, double otherwise) const { return rows.count(key) ? one(key) : otherwise; }
};

/// A front that wraps the nose: heights above and below the leading edge by the distance behind its foremost point, both leaving that
/// point with one radius, so that the curve is smooth there
Outline wrapped(const AlongWall & above, const AlongWall & below, double ahead, double radius, double level, double far_above, double far_below)
{
  std::vector<Complex> z;
  const int n = 200;
  for (int k = -n; k <= n; ++k)
    {
      const double t = double(k) / n, x = std::pow(std::abs(t), 2.5) * (k < 0 ? far_below : far_above), h = (k < 0 ? below : above)(x);
      z.push_back({x - ahead, level + (k < 0 ? -1 : 1) * std::sqrt(2 * radius * x + h * h)});
    }
  return Outline({curve(z)});
}

} // namespace

int main(int argc, char ** argv)
{
  int one = 1;
  libMesh::LibMeshInit init(one, argv);
  if (argc < 2)
    {
      std::cerr << "usage: flare CASE [DIRECTORY|-] [tilt] [levels to write]\n";
      return 2;
    }
  try
    {
      const Case given(argv[1]);
      const std::string where = argc > 2 ? argv[2] : "-";
      const double tilt = argc > 3 ? std::stod(argv[3]) : 10;
      const int written = argc > 4 ? std::stoi(argv[4]) : 3;

      // the body: from 50.8 mm back on the bevel, round the fillet, along the cylinder and up the flare; the nose is at x = 0
      const double R = given.one("fillet"), top = 32.5, back = 50.8;
      const Complex middle(R, top - R), low = middle + std::polar(R, -100 * deg), corner(101.7, top);
      const Outline wall({line(low + std::polar((back - low.real()) / std::cos(10 * deg), -10 * deg), low), arc(middle, low, -170 * deg),
                          line({R, top}, corner), line(corner, corner + std::polar((219.99 - corner.real()) / std::cos(30 * deg), 30 * deg))});
      const double bevel = wall.pieces()[0]->length(), half = R * 85 * deg, nose = bevel + half, edge = nose + half;
      const auto along = [&](double x) { return x < corner.real() ? edge + x - R : wall.corners()[0].at + (x - corner.real()) / std::cos(30 * deg); };

      // the front: heights over the leading edge's level by x, on past the last point along its last slope; under the bevel, a straight one
      std::vector<double> x{0}, h{0};
      for (const auto & p : given.all("front", 2))
        x.push_back(p[0]), h.push_back(p[1] - top);
      const auto heights_there = steady(x, h);
      const double last = x.back(), slope = (h.back() - h[h.size() - 3]) / (last - x[x.size() - 3]);
      const AlongWall above = [&](double s) { return s < last ? heights_there(s) : h.back() + slope * (s - last); };
      // under the bevel by x and r too, or a straight one by its angle
      const auto & under = given.any("under");
      std::vector<double> xu{0}, hu{0};
      if (under[0].size() == 1)
        xu.insert(xu.end(), {1, 2, 3}), hu.insert(hu.end(), {std::tan(under[0][0] * deg), 2 * std::tan(under[0][0] * deg), 3 * std::tan(under[0][0] * deg)});
      else
        for (const auto & p : given.all("under", 2))
          xu.push_back(p[0]), hu.push_back(top - p[1]);
      const auto depths = steady(xu, hu);
      const double last_under = xu.back(), slope_under = (hu.back() - hu[hu.size() - 3]) / (last_under - xu[xu.size() - 3]), margin = given.one("margin");
      const AlongWall below = [&](double s) { return s < last_under ? depths(s) : hu.back() + slope_under * (s - last_under); };
      const auto out = [&](const AlongWall & f) { return AlongWall([&f, margin](double s) { return (1 + margin) * f(s); }); };
      const Outline front = wrapped(above, below, given.one("standoff"), R, top - R, 300, 90);

      const unsigned int levels = 3, fine = 1u << (levels - 1);
      const double growth = 1.10, round = given.one("round", 24); // cells round the fillet on level 0
      std::vector<WallSize> sizes{{nose, 2 * half / round / fine * 0.999, half}};
      for (const char * name : {"separation", "reattachment"})
        for (const auto & p : given.all(name, 3)) // x, spacing on level 0, for so far to each side
          sizes.push_back({along(p[0]), p[1] / fine, p[2]});
      Request r{wall};
      r.nodes = wall_nodes(wall, given.one("largest") / fine, given.one("corner") / fine, std::pow(growth, 1. / fine), fine, 0, sizes);
      r.extension = 60;
      const Outline boundary = wrapped(out(above), out(below), given.one("ahead"), given.one("radius"), top - R, 260, 75);
      r.outer.curve = close_body(boundary, 70);

      // the first cells, by the distance along the wall from the nose, below it under 0
      std::vector<double> places, cells;
      for (const auto & c : given.all("first", 2))
        places.push_back(nose + c[0]), cells.push_back(c[1] * 1e-3);
      r.first = stations(places, cells);
      r.levels = levels, r.named = 0, r.growth = 1.15, r.layers = given.one("layers");
      r.shock = ToShock{front, given.one("across"), given.one("cells")};
      if (tilt > 0)
        r.slide = {tilt, R, 1.5, 4};
      const auto family = generate(init.comm(), r);

      const auto sides = given.all("sides", 4)[0]; // the solver's numbers: wall, inflow, the exit under the bevel, the exit over the flare
      const auto id = [&](int k) { return static_cast<libMesh::boundary_id_type>(sides[k]); };
      const auto stream = given.all("stream", 2)[0]; // Mach number, and degrees up from x
      const double mach = std::asin(1 / stream[0]) / deg;
      std::printf("%s: Mach %.2f, fillet %.3f mm, slid by up to %.0f degrees\n", argv[1], stream[0], R, tilt);
      std::printf("level     cells   faults   scaled Jacobian   skew   growth up   along   round the fillet, length/height   boundary faces the stream by, at x   kink over the corner\n");
      for (unsigned int l = 0; l < levels; ++l)
        {
          const auto & g = family.levels[l];
          const auto m = measure(g);
          Grid metres = g;
          for (auto & p : metres.points)
            p *= 1e-3;
          libMesh::ReplicatedMesh mesh(init.comm());
          metres.fill(mesh, libMesh::QUAD4, {id(0), id(1), id(2), id(3)});
          const auto report = look_over(mesh);
          double ratio = 1, long_cells = 0, kink = 0;
          int about = 0;
          const auto at = [&](unsigned int i) { return r.nodes[std::size_t(i) << (levels - 1 - l)]; };
          for (unsigned int i = 0; i + 1 < g.across; ++i)
            {
              const double gap = at(i + 1) - at(i);
              if (i > 0)
                ratio = std::max({ratio, gap / (at(i) - at(i - 1)), (at(i) - at(i - 1)) / gap});
              if (std::abs((at(i) + at(i + 1)) / 2 - nose) < half)
                ++about, long_cells = std::max(long_cells, gap / std::abs(g.at(i, 1) - g.at(i, 0)));
              for (unsigned int j = 1; i > 0 && j + 1 < g.up; ++j)
                if (const double up = std::abs(g.at(i, j) - g.at(i, 0)); std::abs(at(i) - wall.corners()[0].at) < 20 && up > 1.5)
                  kink = std::max(kink, std::abs(std::arg((g.at(i + 1, j) - g.at(i, j)) / (g.at(i, j) - g.at(i - 1, j)))) / deg);
            }
          const auto f = facing(g, std::polar(1., stream[1] * deg));
          std::printf("%5u %5ux%-4u %7zu %14.3f %10.1f %10.4f %8.4f %12d %16.1f %16.2f, %7.1f %22.1f\n", l, g.across - 1, g.up - 1, report.faults.size(),
                      m.scaled_jacobian, m.skew, m.growth, ratio, about, long_cells, f.least, g.at(f.column, g.up - 1).real(), kink);
          if (f.least < std::max(6., mach))
            throw std::runtime_error("the outer boundary does not face the stream by 6 degrees and the Mach angle");
          if (!report.faults.empty())
            throw std::runtime_error("the mesh has faults and is not written");
          if (where != "-" && int(l) < written)
            write_mesh(mesh, where + "/flare.L" + std::to_string(l) + ".exo");
        }
      return 0;
    }
  catch (const std::exception & e)
    {
      std::cerr << "flare: " << e.what() << "\n";
      return 2;
    }
}
