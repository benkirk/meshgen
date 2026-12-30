// time_poisson quad4|quad9|hex8|hex8-out SIZE FIRST [PETSc's options]: one solve of Poisson's field over a wall (bar P5): its time, the most memory the
// program had, and how far it is from the exact field. A quarter of an annulus, 2 SIZE by SIZE node spacings, or a sixth of a spherical shell, SIZE cells
// each way, between radii 1 and 2, the first cell FIRST tall, 0 for even layers; the wall is the inner circle or sphere, and for hex8-out the outer one. One solve a run, since memory once taken is not given back.
// Under mpiexec, with --multigrid, the solve is shared out (docs/SPRINT-eikonal.md, K3): the time is the slowest rank's and the memory is summed over the ranks, each of which has the whole mesh.
// poisson_reach.sh runs it on one size after another. With --multigrid the field is asked of Solver::multigrid; with --field FILE among the options the field is written to FILE, node by node, as the machine's own doubles.

#include "analytic.h"
#include "field.h"

#include "libmesh/libmesh.h"
#include "libmesh/node.h"
#include "libmesh/parallel.h"
#include "libmesh/replicated_mesh.h"

#include <sys/resource.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <string>

using namespace meshgen;
using libMesh::boundary_id_type;

namespace
{
/// The most memory the program has had, over all ranks; what they share, as its libraries, counts for each
double gigabytes(const libMesh::Parallel::Communicator & comm)
{
  rusage used;
  getrusage(RUSAGE_SELF, &used);
  double all = used.ru_maxrss * 1024. / 1e9;
  comm.sum(all);
  return all;
}
} // namespace

int main(int argc, char ** argv)
{
  const std::string what = argc > 3 ? argv[1] : "";
  if (what != "quad4" && what != "quad9" && what != "hex8" && what != "hex8-out")
    {
      std::fprintf(stderr, "usage: time_poisson quad4|quad9|hex8|hex8-out SIZE FIRST [--multigrid] [--field FILE] [PETSc's options]\n");
      return 2;
    }
  const unsigned int size = std::stoul(argv[2]);
  const double first = std::stod(argv[3]);
  libMesh::LibMeshInit init(argc, argv);
  try
    {
      libMesh::ReplicatedMesh mesh(init.comm());
      const bool outside = what == "hex8-out", solid = outside || what == "hex8";
      if (solid)
        build_shell(mesh, {1, 2, size, first}, size);
      else if (what == "quad4")
        build_annulus(mesh, {1, 2, size, first}, 2 * size, libMesh::QUAD4);
      else
        build_annulus(mesh, {1, 2, size / 2, first}, size, libMesh::QUAD9);
      const auto & comm = mesh.comm();
      const double before = gigabytes(comm);
      comm.barrier();
      const auto start = std::chrono::steady_clock::now();
      const auto phi = solve_poisson(mesh, {boundary_id_type(outside ? outer_side : wall_side)}, libMesh::on_command_line("--multigrid") ? Solver::multigrid : Solver::direct);
      double time = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
      comm.max(time);
      const double all = gigabytes(comm);
      if (comm.rank())
        return 0;
      if (const auto file = libMesh::command_line_next("--field", std::string()); !file.empty())
        if (!std::ofstream(file, std::ios::binary).write(reinterpret_cast<const char *>(phi.data()), phi.size() * sizeof(phi[0])).flush())
          throw std::runtime_error("the field could not be written to " + file);
      double off = 0, squares = 0;
      for (const auto * n : mesh.node_ptr_range())
        {
          const double r = n->norm(), exact = outside ? (4 - r * r) / 6 + 1. / 3 * (0.5 - 1 / r) : solid ? (1 - r * r) / 6 + 8. / 3 * (1 - 1 / r) : (1 - r * r) / 4 + 2 * std::log(r);
          off = std::max(off, std::abs(phi[n->id()] - exact)), squares += std::pow(phi[n->id()] - exact, 2);
        }
      std::printf("%-8s %5u %9zu nodes, first cell %g: %8.2f s, %7.3f GB in all, %7.3f before the solve; off by at most %.4g, root mean square %.4g%s\n", what.c_str(), size,
                  std::size_t(mesh.n_nodes()), first, time, all, before, off, std::sqrt(squares / mesh.n_nodes()),
                  comm.size() > 1 ? ("; on " + std::to_string(comm.size()) + " ranks").c_str() : "");
      return 0;
    }
  catch (const std::exception & e)
    {
      std::fprintf(stderr, "time_poisson: %s\n", e.what());
      return 2;
    }
}
