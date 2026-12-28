// mesh_sample SHAPE FILE [columns layers first]: write a mesh of a simple shape.
// SHAPE: annulus4 (QUAD4), annulus9 (QUAD9) or shell8 (HEX8), between radii 1 and 2; or cone4 or cone9, from the generator: a double
// cone's meridian, 25 then 55 degrees, each side of length 1, and a flat of length 1, the outer boundary 0.8 off. Its first column is the
// axis ahead of the tip, into which the wall is graded; the others slide along the field by at most 20 degrees.
// first: the first cell's height, 0 for even layers (not for the cone). For the cone, columns is the least number between corners.

#include "analytic.h"
#include "faults.h"
#include "generator.h"
#include "mesh_file.h"

#include "libmesh/libmesh.h"
#include "libmesh/replicated_mesh.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

namespace
{

void build_cone(libMesh::ReplicatedMesh & mesh, unsigned int columns, unsigned int layers, double first, libMesh::ElemType type)
{
  using meshgen::Complex;
  const double deg = std::acos(-1.) / 180;
  const Complex a = std::polar(1., 25 * deg), b = a + std::polar(1., 55 * deg);
  meshgen::Request r{meshgen::Outline({meshgen::line(0, a), meshgen::line(a, b), meshgen::line(b, b + 1.)})};
  r.nodes = meshgen::wall_nodes(r.wall, 1. / columns, 0.1 / columns, 1.15, 2, std::min(2 * first, 0.1 / columns));
  r.extension = 2, r.outer.distance = 0.8;
  r.first = [first](double) { return first; };
  r.growth = 1.2, r.layers = layers;
  r.slide = {20, 0.025, 1.5, 4};
  meshgen::generate(mesh.comm(), r).levels.back().fill(mesh, type);
}

} // namespace

int main(int argc, char ** argv)
{
  const std::vector<std::string> args(argv + 1, argv + argc);
  if (args.size() != 2 && args.size() != 5)
    {
      std::cerr << "usage: mesh_sample annulus4|annulus9|shell8|cone4|cone9 FILE [columns layers first]\n";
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
      else if (args[0] == "cone4" || args[0] == "cone9")
        build_cone(mesh, columns, sized ? layers.number : 64, sized ? layers.first : 1e-4,
                   args[0] == "cone4" ? libMesh::QUAD4 : libMesh::QUAD9);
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
