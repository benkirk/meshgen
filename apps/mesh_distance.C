// mesh_distance FILE OUT SIDE-SET...: write the mesh in FILE to OUT with, at every node, the distance to the wall and the unit direction
// away from it (src/wall_distance.h). The wall is the side sets named, by number: the body, and not a plane of symmetry or an axis.
//
// The nodal fields are wall_distance, wall_direction_x, wall_direction_y and, in 3D, wall_direction_z. Fields that FILE has already go
// with them, as they are at its last time step. The mesh is not changed. OUT must not be there yet. It is read back and compared with what
// was meant, bit for bit, and deleted if it is not that.
// Exit code 0 if OUT was written, 2 if not: a mesh with faults is refused, since a cell turned over turns its normal over.

#include "compare.h"
#include "faults.h"
#include "mesh_file.h"
#include "wall_distance.h"

#include "libmesh/boundary_info.h"
#include "libmesh/elem.h"
#include "libmesh/libmesh.h"
#include "libmesh/node.h"
#include "libmesh/replicated_mesh.h"

#include <algorithm>
#include <bit>
#include <charconv>
#include <cstdint>
#include <filesystem>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace
{

using meshgen::NodalField;

libMesh::boundary_id_type side_set(const std::string & word)
{
  libMesh::boundary_id_type id = 0;
  const auto [end, wrong] = std::from_chars(word.data(), word.data() + word.size(), id);
  if (wrong != std::errc() || end != word.data() + word.size())
    throw std::runtime_error("'" + word + "' is not the number of a side set");
  return id;
}

bool same_bits(const NodalField & a, const NodalField & b)
{
  return a.name == b.name && std::equal(a.values.begin(), a.values.end(), b.values.begin(), b.values.end(), [](double x, double y) {
           return std::bit_cast<std::uint64_t>(x) == std::bit_cast<std::uint64_t>(y);
         });
}

/// Every side set, so that one left out, or named by mistake, is seen.
void print_sets(const libMesh::MeshBase & mesh, const std::vector<libMesh::boundary_id_type> & wall)
{
  std::map<libMesh::boundary_id_type, std::size_t> sets;
  for (const auto & [cell, side, id] : mesh.get_boundary_info().build_side_list())
    ++sets[id];
  for (const auto & [id, n] : sets)
    std::cout << "side set " << id << " '" << mesh.get_boundary_info().get_sideset_name(id) << "': " << n << " sides, "
              << (std::find(wall.begin(), wall.end(), id) != wall.end() ? "WALL" : "not wall") << "\n";
}

void check(const libMesh::MeshBase & mesh, const std::vector<NodalField> & fields, const std::string & file)
{
  libMesh::ReplicatedMesh back(mesh.comm());
  std::vector<NodalField> found;
  meshgen::read_mesh(back, file, &found);
  if (!meshgen::differences(mesh, back).empty() || !std::equal(fields.begin(), fields.end(), found.begin(), found.end(), same_bits))
    throw std::runtime_error(file + ": what was read back is not what was written");
}

} // namespace

int main(int argc, char ** argv)
{
  if (argc < 4)
    {
      std::cerr << "usage: mesh_distance FILE OUT SIDE-SET...\n";
      return 2;
    }
  const std::string file = argv[1], out = argv[2];
  const std::vector<std::string> words(argv + 3, argv + argc);
  libMesh::LibMeshInit init(1, argv);
  bool begun = false;
  try
    {
      std::vector<libMesh::boundary_id_type> wall;
      for (const auto & word : words)
        wall.push_back(side_set(word));
      if (std::filesystem::exists(out))
        throw std::runtime_error(out + " is there already");

      libMesh::ReplicatedMesh mesh(init.comm());
      std::vector<NodalField> fields;
      meshgen::read_mesh(mesh, file, &fields);
      if (const auto n = meshgen::look_over(mesh).faults.size())
        throw std::runtime_error(file + " has " + std::to_string(n) + " faults, which mesh_check lists");
      const auto kept = fields.size();
      const auto from = meshgen::wall_distance(mesh, wall);

      fields.push_back({"wall_distance", from.distance});
      const unsigned int ways = (*mesh.elements_begin())->dim();
      for (unsigned int k = 0; k < ways; ++k)
        {
          NodalField part{std::string("wall_direction_") + "xyz"[k], {}};
          for (const auto & way : from.direction)
            part.values.push_back(way(k));
          fields.push_back(std::move(part));
        }
      begun = true;
      meshgen::write_mesh(mesh, out, fields);
      check(mesh, fields, out);

      print_sets(mesh, wall);
      const auto far = std::max_element(from.distance.begin(), from.distance.end());
      const auto & where = mesh.point(far - from.distance.begin());
      std::cout << out << ": " << mesh.n_nodes() << " nodes, " << mesh.n_elem() << " cells; " << kept << " fields kept, " << fields.size() - kept
                << " added\nfurthest from the wall: " << *far << ", at (" << where(0) << ", " << where(1) << ", " << where(2) << ")\n";
      return 0;
    }
  catch (const std::exception & e)
    {
      std::cerr << "mesh_distance: " << e.what() << "\n";
      if (begun)
        std::filesystem::remove(out);
      return 2;
    }
}
