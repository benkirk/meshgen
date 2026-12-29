// earlier DATA: what makes the layers of B2's cylinder turn more sharply than its existing meshes'. The same mesh with its first
// cells' curve as B2 had it, eased over 5 to 20 degrees of the nose circle to each side, and with one first cell all along the wall.
// DATA is test/data/cylinder.txt.

#include "generator.h"

#include "libmesh/libmesh.h"

#include <cmath>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <string>

using namespace meshgen;

int main(int argc, char ** argv)
{
  libMesh::LibMeshInit init(argc, argv);
  std::ifstream file(argc > 1 ? argv[1] : "");
  if (!file)
    {
      std::fprintf(stderr, "usage: earlier test/data/cylinder.txt\n");
      return 2;
    }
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
  const double pi = std::acos(-1.), R = 0.1, nose = 0.05 + pi / 2 * R;
  const Outline wall({line({0.15, -R}, {R, -R}), arc(R, {R, -R}, -pi), line({R, R}, {0.15, R})});
  Request r{wall};
  std::vector<Complex> far;
  for (const auto & c : columns)
    r.nodes.push_back(wall.nearest({c[0], c[1]})), far.push_back({c[2], c[3]});
  r.nodes.back() = wall.length();
  r.extension = 5 * R;
  r.outer.curve = close_body(Outline({curve(far)}), 4 * R);
  r.growth = 1.10, r.layers = 100, r.named = 1, r.levels = 4;
  std::vector<double> places, cells;
  for (const auto & f : first)
    places.push_back(f[0]), cells.push_back(f[1]);
  const auto half = stations(places, cells);
  const AlongWall both = [&](double s) { return half(std::abs(s - nose)); };

  std::printf("largest change of a layer's turn from node to node, degrees, and in brackets how far from the nose, degrees of arc\n");
  std::printf("first cells        level -1       level 0        level 1        level 2        first cell over the station's own\n");
  std::printf("existing meshes ");
  for (const auto & t : today)
    std::printf(" %6.2f        ", t[2]);
  std::printf("\n");
  for (const double reach : {0., 5., 10., 15., 20., -1.})
    {
      r.first = reach > 0 ? eased(both, reach * pi / 180 * R) : reach == 0 ? both : [&](double) { return cells[0]; };
      const auto family = generate(init.comm(), r);
      std::printf("%-16s", reach > 0 ? ("eased over " + std::to_string(int(reach))).c_str() : reach == 0 ? "as in B2" : "one everywhere");
      for (const auto & g : family.levels)
        {
          const auto m = measure(g);
          std::printf(" %6.2f (%4.0f) ", m.turn_jump, std::abs(wall.nearest(g.at(m.turn_column, 0)) - nose) / R * 180 / pi);
        }
      for (std::size_t k = 0; reach >= 0 && k < places.size(); ++k)
        std::printf(" %.3f", r.first(nose + places[k]) / cells[k]);
      std::printf("\n");
    }
}
