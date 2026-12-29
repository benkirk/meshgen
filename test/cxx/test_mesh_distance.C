// The program mesh_distance, run as a user runs it: what it puts in the file, by name, against shapes whose distance is known, and what it
// refuses. The distance itself is tested in test_wall_distance.C.

#include "check.h"
#include "compare.h"
#include "mesh_file.h"
#include "shapes.h"

#include "libmesh/elem.h"
#include "libmesh/node.h"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>

#include <unistd.h>

using namespace libMesh;
using namespace meshgen;

namespace
{

struct Ran
{
  bool well;
  std::string said;
};

Ran run(const std::string & arguments)
{
  const std::string file = "said-" + std::to_string(getpid()) + ".txt"; // the groups run side by side
  const bool well = std::system((std::string(MESH_DISTANCE) + " " + arguments + " > " + file + " 2>&1").c_str()) == 0;
  std::ostringstream said;
  said << std::ifstream(file).rdbuf();
  std::filesystem::remove(file);
  return {well, said.str()};
}

bool holds(const std::string & text, const std::string & part) { return text.find(part) != std::string::npos; }

/// Between radii 1 and 2 with columns square to the wall the distance is r - 1 and the direction the radius's, but where the wall ends.
void what_it_writes(const Parallel::Communicator & comm)
{
  for (const auto type : cell_types)
    for (const bool outer : {false, true}) // the wall inside alone, or both walls
      {
        ReplicatedMesh a(comm), b(comm);
        build(a, type, {1, 2, 9, 1e-3}, 32);
        const NodalField before{"pressure", std::vector<Real>(a.max_node_id(), 0.1)};
        write_mesh(a, "in.e", {before});
        std::filesystem::remove("out.e");
        const auto ran = run(std::string("in.e out.e 1") + (outer ? " 2" : ""));
        CHECK(ran.well);
        CHECK(holds(ran.said, "side set 1 'wall': ") && holds(ran.said, "side set 3 'end_1': "));
        CHECK(holds(ran.said, std::string("side set 2 'outer': ") + (type == HEX8 ? "1024 sides, " : "32 sides, ") + (outer ? "WALL" : "not wall")));
        CHECK(holds(ran.said, "1 fields kept, "));
        std::vector<NodalField> fields;
        read_mesh(b, "out.e", &fields);
        CHECK(differences(a, b).empty());
        std::vector<std::string> names;
        for (const auto & f : fields)
          names.push_back(f.name);
        std::vector<std::string> wanted{"pressure", "wall_distance", "wall_direction_x", "wall_direction_y"};
        if (type == HEX8)
          wanted.push_back("wall_direction_z");
        CHECK(names == wanted);
        if (names != wanted)
          continue;
        CHECK(fields[0].values == before.values);
        double distance = 0, direction = 0, length = 0;
        for (const auto * n : b.node_ptr_range())
          {
            const Real r = n->norm();
            const bool near_outer = outer && r > 1.5;
            Point way;
            for (std::size_t k = 2; k < fields.size(); ++k)
              way(k - 2) = fields[k].values[n->id()];
            length = std::max(length, std::abs(way.norm() - 1));
            distance = std::max(distance, std::abs(fields[1].values[n->id()] - (near_outer ? 2 - r : r - 1)));
            if (r > 1 + 1e-9 && !near_outer)
              direction = std::max(direction, (way - *n / r).norm());
            if (near_outer)
              CHECK(way * *n < -0.99 * r);
          }
        CHECK(length < 1e-14);
        CHECK(distance < (outer ? 2.5e-3 : 1e-14)); // the outer wall's sides are chords, off the circle by their sag
        CHECK(direction < 1e-10);
      }
}

void what_it_refuses(const Parallel::Communicator & comm)
{
  ReplicatedMesh a(comm);
  build(a, QUAD4, {1, 2, 4, 0}, 4);
  write_mesh(a, "sound.e");
  write_mesh(a, "has.e", {{"wall_distance", std::vector<Real>(a.max_node_id())}});
  a.node_ref(6) = Point(9, 9);
  write_mesh(a, "faults.e");
  const auto refuses_to = [](const std::string & arguments, const std::string & why) {
    std::filesystem::remove("not.e");
    const auto ran = run(arguments);
    if (ran.well || !holds(ran.said, why))
      std::printf("  mesh_distance %s: %s\n", arguments.c_str(), ran.said.c_str());
    CHECK(!ran.well);
    CHECK(holds(ran.said, why));
    CHECK(!std::filesystem::exists("not.e"));
  };
  refuses_to("sound.e not.e", "usage: ");
  refuses_to("sound.e not.e 99", "no side set 99");
  refuses_to("sound.e not.e 1 99", "no side set 99");
  for (const char * word : {"wall", "1x", "1.5", "99999999999"})
    refuses_to(std::string("sound.e not.e ") + word, std::string("'") + word + "' is not the number of a side set");
  refuses_to("faults.e not.e 1", "faults, which mesh_check lists");
  refuses_to("has.e not.e 1", "two nodal fields are named wall_distance");
  refuses_to("none.e not.e 1", "no such file");
  refuses_to("sound.e not.txt 1", "ends in .e, .exo or .exd");
  // over itself, or over another file, which stays as it was
  for (const char * out : {"sound.e", "has.e"})
    {
      const auto size = std::filesystem::file_size(out);
      const auto time = std::filesystem::last_write_time(out);
      refuses_to(std::string("sound.e ") + out + " 1", "is there already");
      CHECK(std::filesystem::file_size(out) == size && std::filesystem::last_write_time(out) == time);
    }
}

} // namespace

int main(int argc, char ** argv)
{
  std::filesystem::create_directory("mesh_distance_files"); // apart from the files of other tests
  std::filesystem::current_path("mesh_distance_files");
  return run_tests(argc, argv, {{"what it writes", what_it_writes}, {"what it refuses", what_it_refuses}});
}
