// along_columns FILE WALL [OUTER CASE]: a layered mesh by its wall distance. FILE is what mesh_distance wrote, of QUAD4 or HEX8; WALL is the
// number of its wall's side set. It prints
//   - how much longer the way from the wall to a node is along its own column than the distance: nothing for a straight column square to the
//     wall. It is never shorter; exit code 1 if it is found to be;
//   - the first cells' heights, by the distance and along the column, and the cells along the wall;
//   - where the wall ends, the angle from the direction there to that at the next node of the wall: what the end's normal, being from one side,
//     leans by if the wall goes on beyond the end as it came;
//   - with OUTER, the outer side's set, and a CASE file whose `front` is in mm: the room between the front and the outer side.
// This is a diagnostic: it compares the mesh with itself, and proves nothing about the distance but that it is not too long.

#include "case.h"
#include "columns.h"
#include "mesh_file.h"
#include "wall_distance.h"

#include "libmesh/boundary_info.h"
#include "libmesh/elem.h"
#include "libmesh/libmesh.h"
#include "libmesh/node.h"
#include "libmesh/replicated_mesh.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

using namespace meshgen;
using libMesh::dof_id_type;
using libMesh::Point;

namespace
{

std::vector<double> field(const std::vector<NodalField> & fields, const std::string & name)
{
  for (const auto & f : fields)
    if (f.name == name)
      return f.values;
  throw std::runtime_error("no nodal field " + name + ": is the file from mesh_distance?");
}

double degrees(const Point & a, const Point & b) { return std::atan2(a.cross(b).norm(), a * b) * 180 / std::acos(-1.); }

std::string at(const Point & p)
{
  char text[80];
  std::snprintf(text, sizeof text, "(%.6g, %.6g, %.6g)", p(0), p(1), p(2));
  return text;
}

/// The least and the largest of some numbers, each with its place.
struct Range
{
  double least = std::numeric_limits<double>::infinity(), most = -least;
  Point low, high;
  void take(double x, const Point & p)
  {
    if (x < least)
      least = x, low = p;
    if (x > most)
      most = x, high = p;
  }
  void print(const char * what) const
  {
    std::printf("%-38s %.4g at %s to %.4g at %s\n", what, least, at(low).c_str(), most, at(high).c_str());
  }
};

/// How much longer the columns are than the distance. False if one is shorter.
bool columns_against_distance(const libMesh::MeshBase & mesh, const std::vector<OnColumn> & on, const std::vector<double> & distance)
{
  const double far = *std::max_element(distance.begin(), distance.end());
  std::size_t off = 0, reached = 0;
  double shorter = 0;
  for (const auto * n : mesh.node_ptr_range())
    if (on[n->id()].foot == libMesh::DofObject::invalid_id)
      ++off;
    else
      ++reached, shorter = std::max(shorter, distance[n->id()] - on[n->id()].length);
  std::printf("%zu nodes on a column from the wall, %zu on none; furthest from the wall %.4g\n", reached, off, far);
  std::printf("a column longer than the distance, for nodes no further from the wall than\n");
  for (const double part : {1e-3, 1e-2, 0.1, 1.})
    {
      std::size_t some = 0, percent = 0;
      double worst = 0;
      dof_id_type where = 0;
      for (const auto * n : mesh.node_ptr_range())
        if (const auto i = n->id(); on[i].foot != libMesh::DofObject::invalid_id && on[i].layer > 0 && distance[i] <= part * far)
          {
            const double more = on[i].length / distance[i] - 1;
            ++some, percent += more > 0.01;
            if (more > worst)
              worst = more, where = i;
          }
      std::printf("  %8.4g (%5.1f%% of the furthest): %8zu nodes, by at most %8.4f%%", part * far, 100 * part, some, 100 * worst);
      if (some)
        std::printf("; by over 1%% at %5.1f%% of them", 100. * percent / some);
      if (worst > 1e-9)
        std::printf("; the most at %s, column from %s", at(mesh.point(where)).c_str(), at(mesh.point(on[where].foot)).c_str());
      std::printf("\n");
    }
  std::printf("a column shorter than the distance: by at most %.2g\n", shorter);
  return shorter <= 1e-12 * far;
}

void cells_at_the_wall(const libMesh::MeshBase & mesh, const std::vector<OnColumn> & on, const std::vector<double> & distance,
                       const std::vector<Point> & direction, const std::vector<WallSide> & sides)
{
  Range height, along_column, along_wall;
  for (const auto * n : mesh.node_ptr_range())
    if (const auto & c = on[n->id()]; c.foot != libMesh::DofObject::invalid_id && c.layer == 1)
      height.take(distance[n->id()], mesh.point(c.foot)), along_column.take(c.length / distance[n->id()] - 1, mesh.point(c.foot));

  // the wall's own edges, or nodes in the plane, that only one side has are where it ends
  std::map<dof_id_type, std::set<dof_id_type>> next;
  std::map<std::set<dof_id_type>, int> shared;
  for (const auto & s : sides)
    for (unsigned int k = 0; k < (s.number == 2 ? 1 : s.number); ++k)
      {
        const unsigned int m = (k + 1) % s.number;
        along_wall.take((s.points[k] - s.points[m]).norm(), (s.points[k] + s.points[m]) / 2);
        next[s.nodes[k]].insert(s.nodes[m]), next[s.nodes[m]].insert(s.nodes[k]);
        if (s.number == 2)
          ++shared[{s.nodes[k]}], ++shared[{s.nodes[m]}];
        else
          ++shared[{s.nodes[k], s.nodes[m]}];
      }
  std::set<dof_id_type> ends;
  for (const auto & [part, n] : shared)
    if (n == 1)
      ends.insert(part.begin(), part.end());
  height.print("first cells' heights, by the distance");
  std::printf("%-38s %.4f%% more at most, at %s\n", "  along the column", 100 * along_column.most, at(along_column.high).c_str());
  along_wall.print("cells along the wall");
  Range lean;
  for (const auto e : ends)
    for (const auto n : next[e])
      if (!ends.count(n))
        {
          const double angle = degrees(direction[e], direction[n]);
          lean.take(angle, mesh.point(e));
          if (ends.size() <= 4)
            std::printf("the wall ends at %s: the direction there and at the next node are %.4g degrees apart\n", at(mesh.point(e)).c_str(), angle);
        }
  if (ends.size() > 4)
    std::printf("the wall ends at %zu nodes: the direction there and at the next node inside, where it has one, are at most %.4g degrees apart, at %s\n", ends.size(), lean.most, at(lean.high).c_str());
}

/// The least distance from each point of the front to the outer side, below 0 for a point beyond it.
void room(const std::vector<WallSide> & outer, const std::vector<Complex> & front)
{
  Range r;
  std::vector<Foot> feet;
  for (const auto & z : front)
    {
      const Point p(z.real() * 1e-3, z.imag() * 1e-3);
      double least = std::numeric_limits<double>::infinity(), sign = 1;
      for (const auto & side : outer)
        {
          feet.clear(), side.feet(p, feet);
          for (const auto & f : feet)
            if (f.distance < least)
              least = f.distance, sign = f.from * side.normal(f.u, f.v) < 0 ? 1 : -1;
        }
      r.take(sign * least, p);
    }
  r.print("room outside the front's points");
}

} // namespace

int main(int argc, char ** argv)
{
  if (argc != 3 && argc != 5)
    {
      std::fprintf(stderr, "usage: along_columns FILE WALL [OUTER CASE]\n");
      return 2;
    }
  const std::vector<std::string> args(argv + 1, argv + argc);
  libMesh::LibMeshInit init(1, argv);
  try
    {
      libMesh::ReplicatedMesh mesh(init.comm());
      std::vector<NodalField> fields;
      read_mesh(mesh, args[0], &fields);
      mesh.prepare_for_use();
      const libMesh::boundary_id_type wall = std::stoi(args[1]);
      const auto distance = field(fields, "wall_distance");
      std::vector<Point> direction(distance.size());
      for (unsigned int k = 0; k < mesh.mesh_dimension(); ++k)
        {
          const auto part = field(fields, std::string("wall_direction_") + "xyz"[k]);
          for (std::size_t n = 0; n < part.size(); ++n)
            direction[n](k) = part[n];
        }
      const auto on = on_columns(mesh, {wall});
      const bool sound = columns_against_distance(mesh, on, distance);
      cells_at_the_wall(mesh, on, distance, direction, wall_sides(mesh, {wall}));
      if (args.size() == 4)
        room(wall_sides(mesh, {static_cast<libMesh::boundary_id_type>(std::stoi(args[2]))}), Case(args[3]).points("front"));
      return sound ? 0 : 1;
    }
  catch (const std::exception & e)
    {
      std::fprintf(stderr, "along_columns: %s\n", e.what());
      return 2;
    }
}
