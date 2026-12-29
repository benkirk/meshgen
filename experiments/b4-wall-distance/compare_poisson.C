// compare_poisson circle|ellipse|sphere|corner|box SIZE  [window X0 X1 Y0 Y1 Z OUT] [PETSc's options]
// compare_poisson FILE WALL                              [the same]
//
// Finding P4: the distance and direction that Poisson's field gives, beside the exact ones, at every node of a mesh made here or in a file. By how far off the
// wall a node is, in parts of the furthest, it prints: Poisson's distance over the exact one, the least and the most; the angle between the two directions, half of the
// nodes and 95 in 100 of them being under the first two numbers, and the most; how much each direction turns from one end of a cell's edge to the other at most; and where
// the most of the angle is, and of the turn of Poisson's.
//
// The shapes, wall first: a circle of radius 1 in one of 2; an ellipse of half axes 2 and 1 and the curve 1 off it; a sphere of radius 1 in one of 2, a sixth of it;
// a plane wall that turns up by 30 degrees, the other side 1 off; and a cube of side 1 whose three sides at 0 are the wall, as where a floor meets two walls. No flux
// through anything but the wall. The gradient is the average over the elements (src/recover.h); least squares, on the same field, is given a line.
//
// window: the cells of a mesh in the plane inside it, or the faces of a mesh in space on the layer of nodes nearest to Z, go to the text file OUT, a line each with the
// four corners' x, y, and the directions and distances by both ways: for pictures.py.

#include "analytic.h"
#include "faults.h"
#include "field.h"
#include "mesh_file.h"
#include "recover.h"
#include "wall_distance.h"

#include "libmesh/boundary_info.h"
#include "libmesh/elem.h"
#include "libmesh/libmesh.h"
#include "libmesh/mesh_generation.h"
#include "libmesh/node.h"
#include "libmesh/replicated_mesh.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>

using namespace meshgen;
using libMesh::Point;

namespace
{

const double pi = std::acos(-1.);

double degrees(const Point & a, const Point & b) { return std::atan2(a.cross(b).norm(), a * b) * 180 / pi; }

/// The shape's mesh and the side sets that are its wall. `n`: node spacings along the wall, round the ring or on each side of the corner, or cells each way in space.
std::vector<libMesh::boundary_id_type> build(libMesh::ReplicatedMesh & mesh, const std::string & what, int n)
{
  if (what == "sphere")
    {
      build_shell(mesh, {1, 2, unsigned(n), 0.1 / n}, n);
      return {wall_side};
    }
  if (what == "box")
    {
      libMesh::MeshTools::Generation::build_cube(mesh, n, n, n, 0, 1, 0, 1, 0, 1, libMesh::HEX8);
      const auto f = fractions(n, 0.2 / n);
      for (auto * node : mesh.node_ptr_range())
        for (int k = 0; k < 3; ++k)
          (*node)(k) = f[std::lround((*node)(k) * n)];
      auto & sets = mesh.get_boundary_info();
      std::vector<libMesh::boundary_id_type> wall;
      for (const char * side : {"left", "bottom", "back"}) // at x, y and z of 0
        wall.push_back(sets.get_id_by_name(side));
      return wall;
    }
  std::vector<Point> wall, outer;
  if (what == "corner")
    {
      const double turn = pi / 6, half = std::tan(turn / 2);
      const Point up(std::cos(turn), std::sin(turn)), off(-std::sin(turn), std::cos(turn)), knee(-half, 1);
      for (int i = 0; i <= 2 * n; ++i)
        {
          const double t = double(i - n) / n;
          wall.push_back(t < 0 ? Point(t, 0) : Point(up * t));
          outer.push_back(t < 0 ? Point(knee + Point(t, 0) * (1 - half)) : Point(knee + up * (t * (1 - half))));
          if (i == 2 * n)
            outer.back() = up + off;
        }
      build_columns(mesh, wall, outer, fractions(n, 0.1 / n), libMesh::QUAD4);
      return {wall_side};
    }
  const double a = what == "ellipse" ? 2 : 1;
  for (int i = 0; i < n; ++i)
    {
      const double t = -2 * pi * i / n;
      wall.push_back(Point(a * std::cos(t), std::sin(t))), outer.push_back(wall.back() + Point(std::cos(t), a * std::sin(t)).unit());
    }
  build_columns(mesh, wall, outer, fractions(n / 4, 0.4 / n), libMesh::QUAD4, true);
  return {wall_side};
}

void compare(const libMesh::MeshBase & mesh, const FromWall & exact, const FromWall & poisson)
{
  const double far = *std::max_element(exact.distance.begin(), exact.distance.end());
  std::printf("furthest from the wall %.4g\n  of the furthest     nodes   Poisson's distance over the exact   angle between: half, 95%%, most   turn along an edge: exact, Poisson   the most of the angle at, of Poisson's turn at\n", far);
  const std::vector<double> parts{0, 0.001, 0.01, 0.1, 0.3, 0.6, 1};
  for (std::size_t k = 1; k < parts.size(); ++k)
    {
      const auto in = [&](libMesh::dof_id_type n) { return exact.distance[n] > parts[k - 1] * far && exact.distance[n] <= parts[k] * far; };
      std::vector<double> angle;
      double least = 1e30, most = 0, turn[2] = {0, 0}, widest = -1;
      Point at, turned_at;
      for (const auto * node : mesh.node_ptr_range())
        if (const auto n = node->id(); in(n))
          {
            const double over = poisson.distance[n] / exact.distance[n];
            least = std::min(least, over), most = std::max(most, over);
            angle.push_back(degrees(exact.direction[n], poisson.direction[n]));
            if (angle.back() > widest)
              widest = angle.back(), at = *node;
          }
      if (angle.empty())
        continue;
      for (const auto * cell : mesh.element_ptr_range())
        for (const auto e : cell->edge_index_range())
          {
            const auto ends = cell->nodes_on_edge(e);
            const auto a = cell->node_id(ends[0]), b = cell->node_id(ends[1]);
            if (in(a) && in(b))
              {
                turn[0] = std::max(turn[0], degrees(exact.direction[a], exact.direction[b]));
                if (const double t = degrees(poisson.direction[a], poisson.direction[b]); t > turn[1])
                  turn[1] = t, turned_at = mesh.point(a);
              }
          }
      std::sort(angle.begin(), angle.end());
      std::printf("  %5.1f%% to %5.1f%%  %8zu   %8.4f to %8.4f              %6.2f  %6.2f  %6.2f               %6.2f  %6.2f   (%.4g, %.4g, %.4g), (%.4g, %.4g, %.4g)\n", 100 * parts[k - 1], 100 * parts[k], angle.size(), least, most,
                  angle[angle.size() / 2], angle[angle.size() * 95 / 100], angle.back(), turn[0], turn[1], at(0), at(1), at(2), turned_at(0), turned_at(1), turned_at(2));
    }
}

void write_window(const libMesh::MeshBase & mesh, const FromWall & exact, const FromWall & poisson, const std::vector<double> & box, const std::string & file)
{
  double layer = 0, near = 1e30;
  if (mesh.mesh_dimension() == 3)
    for (const auto * n : mesh.node_ptr_range())
      if (std::abs((*n)(2) - box[4]) < near)
        near = std::abs((*n)(2) - box[4]), layer = (*n)(2);
  std::FILE * out = std::fopen(file.c_str(), "w");
  if (!out)
    throw std::runtime_error(file + " can not be written");
  std::fprintf(out, "# for each corner: x y, the exact direction's x y z and distance, Poisson's; z = %g\n", layer);
  const auto put = [&](const libMesh::Elem & face) {
    for (const auto & n : face.node_ref_range())
      if (n(0) < box[0] || n(0) > box[1] || n(1) < box[2] || n(1) > box[3] || std::abs(n(2) - layer) > 1e-12)
        return;
    for (const auto & n : face.node_ref_range())
      {
        std::fprintf(out, "%.8g %.8g ", n(0), n(1));
        for (const auto * from : {&exact, &poisson})
          std::fprintf(out, "%.5g %.5g %.5g %.6g ", from->direction[n.id()](0), from->direction[n.id()](1), from->direction[n.id()](2), from->distance[n.id()]);
      }
    std::fprintf(out, "\n");
  };
  for (const auto * cell : mesh.element_ptr_range())
    if (mesh.mesh_dimension() == 2)
      put(*cell);
    else
      for (const auto s : cell->side_index_range())
        if (cell->neighbor_ptr(s) == nullptr || cell->id() < cell->neighbor_ptr(s)->id())
          put(*cell->build_side_ptr(s));
  std::fclose(out);
}

} // namespace

int main(int argc, char ** argv)
{
  if (argc < 3 || (argc > 3 && std::string(argv[3]) == "window" && argc < 10))
    {
      std::fprintf(stderr, "usage: compare_poisson SHAPE SIZE | FILE WALL [window X0 X1 Y0 Y1 Z OUT] [PETSc's options]\n");
      return 2;
    }
  const std::string what = argv[1];
  const int number = std::atoi(argv[2]);
  const bool window = argc > 3 && std::string(argv[3]) == "window";
  std::vector<double> box;
  for (int k = 4; window && k < 9; ++k)
    box.push_back(std::atof(argv[k]));
  const std::string out = window ? argv[9] : "";
  libMesh::LibMeshInit init(argc, argv);
  try
    {
      libMesh::ReplicatedMesh mesh(init.comm());
      std::vector<libMesh::boundary_id_type> wall;
      if (what == "circle" || what == "ellipse" || what == "sphere" || what == "corner" || what == "box")
        wall = build(mesh, what, number);
      else
        read_mesh(mesh, what), mesh.prepare_for_use(), wall = {libMesh::boundary_id_type(number)};
      if (!look_over(mesh).faults.empty())
        throw std::runtime_error("the mesh has faults");
      std::printf("== %s %d: %zu nodes\n", what.substr(what.rfind('/') + 1).c_str(), number, std::size_t(mesh.n_nodes()));
      const auto exact = wall_distance(mesh, wall);
      const auto phi = solve_poisson(mesh, wall);
      const auto poisson = poisson_distance(phi, gradient_by_elements(mesh, phi)), other = poisson_distance(phi, gradient_by_least_squares(mesh, phi));
      compare(mesh, exact, poisson);
      double most = 0, turned = 0;
      const double far = *std::max_element(exact.distance.begin(), exact.distance.end());
      for (const auto * node : mesh.node_ptr_range())
        if (const auto n = node->id(); exact.distance[n] > 0)
          {
            most = std::max(most, std::abs(other.distance[n] - poisson.distance[n]) / far);
            if (exact.distance[n] < 0.5 * far)
              turned = std::max(turned, degrees(other.direction[n], poisson.direction[n]));
          }
      std::printf("  least squares against elements: the distance differs by at most %.2g of the furthest; the direction, in the lower half, by at most %.2g degrees\n", most, turned);
      if (window)
        write_window(mesh, exact, poisson, box, out);
      return 0;
    }
  catch (const std::exception & e)
    {
      std::fprintf(stderr, "compare_poisson: %s\n", e.what());
      return 2;
    }
}
