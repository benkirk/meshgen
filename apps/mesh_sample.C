// mesh_sample SHAPE FILE [columns layers first]: write a mesh of an analytic shape, between radii 1 and 2.
// SHAPE: annulus4 (QUAD4), annulus9 (QUAD9) or shell8 (HEX8). first: the first cell's height, 0 for even layers.

#include "analytic.h"
#include "faults.h"
#include "mesh_file.h"

#include "libmesh/libmesh.h"
#include "libmesh/replicated_mesh.h"

#include <iostream>
#include <string>
#include <vector>

int main(int argc, char ** argv)
{
  const std::vector<std::string> args(argv + 1, argv + argc);
  if (args.size() != 2 && args.size() != 5)
    {
      std::cerr << "usage: mesh_sample annulus4|annulus9|shell8 FILE [columns layers first]\n";
      return 2;
    }
  libMesh::LibMeshInit init(argc, argv);
  try
    {
      const bool sized = args.size() == 5;
      const unsigned int columns = sized ? std::stoul(args[2]) : 16;
      const meshgen::Layers layers{1, 2, sized ? static_cast<unsigned int>(std::stoul(args[3])) : 12,
                                   sized ? std::stod(args[4]) : 0};
      libMesh::ReplicatedMesh mesh(init.comm());
      if (args[0] == "annulus4")
        meshgen::build_annulus(mesh, layers, columns, libMesh::QUAD4);
      else if (args[0] == "annulus9")
        meshgen::build_annulus(mesh, layers, columns, libMesh::QUAD9);
      else if (args[0] == "shell8")
        meshgen::build_shell(mesh, layers, columns);
      else
        throw std::runtime_error("no shape '" + args[0] + "'");
      if (!meshgen::look_over(mesh).faults.empty())
        throw std::runtime_error("the mesh has faults and is not written");
      meshgen::write_mesh(mesh, args[1]);
      std::cout << args[1] << ": " << mesh.n_nodes() << " nodes, " << mesh.n_elem() << " cells\n";
      return 0;
    }
  catch (const std::exception & e)
    {
      std::cerr << "mesh_sample: " << e.what() << "\n";
      return 2;
    }
}
