// mesh_same A B: whether two Exodus meshes are the same, bit for bit, and if not what differs and where (src/compare.h).
// Nodal fields in the files are not compared.
// Exit code 0 if they are, 1 if they are not, 2 if they could not be looked at.

#include "compare.h"
#include "mesh_file.h"

#include "libmesh/libmesh.h"
#include "libmesh/replicated_mesh.h"

#include <iostream>

int main(int argc, char ** argv)
{
  if (argc != 3)
    {
      std::cerr << "usage: mesh_same A B\n";
      return 2;
    }
  const std::string one = argv[1], other = argv[2];
  libMesh::LibMeshInit init(argc, argv);
  try
    {
      libMesh::ReplicatedMesh a(init.comm()), b(init.comm());
      meshgen::read_mesh(a, one);
      meshgen::read_mesh(b, other);
      const auto said = meshgen::differences(a, b);
      for (const auto & line : said)
        std::cout << "DIFFERENT: " << line << "\n";
      if (said.empty())
        std::cout << "the same: " << a.n_nodes() << " nodes, " << a.n_elem() << " cells\n";
      return said.empty() ? 0 : 1;
    }
  catch (const std::exception & e)
    {
      std::cerr << "mesh_same: " << e.what() << "\n";
      return 2;
    }
}
