// mesh_check FILE: what an Exodus mesh holds and what is wrong with it.
// Exit code 0 for a sound mesh, 1 for one with faults, 2 for one that could not be looked at.

#include "faults.h"
#include "mesh_file.h"

#include "libmesh/boundary_info.h"
#include "libmesh/elem.h"
#include "libmesh/enum_to_string.h"
#include "libmesh/libmesh.h"
#include "libmesh/replicated_mesh.h"

#include <iostream>
#include <map>

namespace
{

void print_contents(const libMesh::MeshBase & mesh, const meshgen::MeshReport & r)
{
  std::cout << mesh.n_nodes() << " nodes, " << mesh.n_elem() << " cells\n";
  std::map<std::pair<libMesh::subdomain_id_type, libMesh::ElemType>, std::size_t> blocks;
  std::map<libMesh::boundary_id_type, std::size_t> sets;
  for (const auto * e : mesh.element_ptr_range())
    ++blocks[{e->subdomain_id(), e->type()}];
  for (const auto & [cell, side, id] : mesh.get_boundary_info().build_side_list())
    ++sets[id];
  for (const auto & [block, n] : blocks)
    std::cout << "block " << block.first << " '" << mesh.subdomain_name(block.first) << "': " << n << " "
              << libMesh::Utility::enum_to_string(block.second) << "\n";
  for (const auto & [id, n] : sets)
    std::cout << "side set " << id << " '" << mesh.get_boundary_info().get_sideset_name(id) << "': " << n << " sides\n";
  std::cout << r.boundary_sides << " boundary sides\nsmallest scaled Jacobian " << r.smallest_scaled_jacobian
            << ", cell " << r.smallest_at << "\n";
}

void print_faults(const meshgen::MeshReport & r)
{
  constexpr std::size_t shown = 5;
  for (const auto kind : meshgen::fault_kinds)
    {
      if (const auto n = r.count(kind))
        std::cout << "FAULT: " << meshgen::words(kind) << ": " << n << (n > shown ? ", the first of them:\n" : "\n");
      std::size_t k = 0;
      for (const auto & f : r.faults)
        if (f.kind == kind && k++ < shown)
          {
            std::cout << "  ";
            for (const auto c : f.cells)
              std::cout << "cell " << c << " ";
            for (const auto n : f.nodes)
              std::cout << "node " << n << " ";
            std::cout << "at (" << f.where(0) << ", " << f.where(1) << ", " << f.where(2) << ")\n";
          }
    }
}

} // namespace

int main(int argc, char ** argv)
{
  if (argc != 2)
    {
      std::cerr << "usage: mesh_check FILE\n";
      return 2;
    }
  const std::string file = argv[1];
  libMesh::LibMeshInit init(argc, argv);
  try
    {
      libMesh::ReplicatedMesh mesh(init.comm());
      meshgen::read_mesh(mesh, file);
      const auto r = meshgen::look_over(mesh);
      print_contents(mesh, r);
      print_faults(r);
      std::cout << (r.faults.empty() ? "sound\n" : "NOT SOUND\n");
      return r.faults.empty() ? 0 : 1;
    }
  catch (const std::exception & e)
    {
      std::cerr << "mesh_check: " << e.what() << "\n";
      return 2;
    }
}
