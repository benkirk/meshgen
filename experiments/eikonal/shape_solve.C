// shape_solve MESH poisson|field [--refined] [--out FILE] [PETSc's options]: one solve on a shape with no exact field (step G3 of docs/SPRINT-eikonal.md), its time and the most
// memory the program had. With --out the field is written to FILE, node by node, as the machine's own doubles.
//
// MESH is a file whose side sets 1 and 2 are the wall and the outer side; or box:N, a cube of side 1 whose three sides at 0 are the wall, N cells each way; or shell:N, a sixth
// of a shell between radii 1 and 2. poisson: lap(phi) = -1 with 0 on the wall. field: the one the generator follows, 0 on the wall and 1 on the outer side; not for the box, whose
// outer sides touch the wall.
//
// --refined: every cell is first cut into 4, or 8 in space, at the middles of its edges. The shape stays the one the cells had, and FILE has the values at the first mesh's nodes
// only: what the field on the first mesh is off by, seen from a mesh twice as fine.

#include "analytic.h"
#include "field.h"
#include "mesh_file.h"

#include "libmesh/boundary_info.h"
#include "libmesh/elem.h"
#include "libmesh/libmesh.h"
#include "libmesh/mesh_generation.h"
#include "libmesh/mesh_modification.h"
#include "libmesh/mesh_refinement.h"
#include "libmesh/node.h"
#include "libmesh/replicated_mesh.h"

#include <sys/resource.h>

#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace meshgen;

int main(int argc, char ** argv)
{
  const std::string what = argc > 2 ? argv[1] : "", which = argc > 2 ? argv[2] : "";
  if (which != "poisson" && which != "field")
    {
      std::fprintf(stderr, "usage: shape_solve FILE|box:N|shell:N poisson|field [--refined] [--out FILE] [PETSc's options]\n");
      return 2;
    }
  libMesh::LibMeshInit init(argc, argv);
  try
    {
      libMesh::ReplicatedMesh mesh(init.comm());
      mesh.allow_renumbering(false);
      std::vector<libMesh::boundary_id_type> wall{wall_side};
      if (what.rfind("box:", 0) == 0)
        {
          if (which == "field")
            throw std::invalid_argument("the box's outer sides touch its wall: no field is 0 on one and 1 on the other");
          const int n = std::stoi(what.substr(4));
          libMesh::MeshTools::Generation::build_cube(mesh, n, n, n, 0, 1, 0, 1, 0, 1, libMesh::HEX8);
          const auto f = fractions(n, 0.2 / n);
          for (auto * node : mesh.node_ptr_range())
            for (int k = 0; k < 3; ++k)
              (*node)(k) = f[std::lround((*node)(k) * n)];
          wall.clear();
          for (const char * side : {"left", "bottom", "back"}) // at x, y and z of 0
            wall.push_back(mesh.get_boundary_info().get_id_by_name(side));
        }
      else if (what.rfind("shell:", 0) == 0)
        {
          const unsigned int n = std::stoul(what.substr(6));
          build_shell(mesh, {1, 2, n, 0.1 / n}, n);
        }
      else
        read_mesh(mesh, what), mesh.prepare_for_use();

      const auto first = mesh.max_node_id();
      if (libMesh::on_command_line("--refined"))
        {
          std::vector<libMesh::Point> was;
          for (libMesh::dof_id_type n = 0; n < first; ++n)
            was.push_back(mesh.point(n));
          libMesh::MeshRefinement(mesh).uniformly_refine(1);
          libMesh::MeshTools::Modification::flatten(mesh);
          // the cells that were cut have left their numbers empty, and solve_laplace, which asks for the first cell again and again, would step over them all each time
          std::vector<libMesh::dof_id_type> numbers;
          for (const auto * cell : mesh.element_ptr_range())
            numbers.push_back(cell->id());
          for (std::size_t k = 0; k < numbers.size(); ++k)
            if (numbers[k] != k)
              mesh.renumber_elem(numbers[k], k);
          for (libMesh::dof_id_type n = 0; n < first; ++n)
            if (!(mesh.point(n) == was[n]))
              throw std::runtime_error("cutting the cells has moved or renumbered node " + std::to_string(n));
        }

      const auto start = std::chrono::steady_clock::now();
      const auto phi = which == "poisson" ? solve_poisson(mesh, wall) : solve_field(mesh);
      const double time = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
      if (const auto file = libMesh::command_line_next("--out", std::string()); !file.empty())
        if (!std::ofstream(file, std::ios::binary).write(reinterpret_cast<const char *>(phi.data()), first * sizeof(phi[0])).flush())
          throw std::runtime_error("the field could not be written to " + file);
      rusage used;
      getrusage(RUSAGE_SELF, &used);
      std::printf("%s %s: %zu nodes, %.2f s, %.3f GB\n", what.c_str(), which.c_str(), std::size_t(mesh.n_nodes()), time, used.ru_maxrss * 1024. / 1e9);
      return 0;
    }
  catch (const std::exception & e)
    {
      std::fprintf(stderr, "shape_solve: %s\n", e.what());
      return 2;
    }
}
