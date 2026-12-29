// time_search [quad4 | quad9 | hex8 ...]: how the time of the wall distance grows with the mesh (bar X7), on three sizes of a quarter of an
// annulus or a sixth of a spherical shell, the columns turned by 0.3 radians on the way out and the first cell 1e-5 of the wall's radius. The
// time is the least of three; it holds all of the work: taking the wall's sides, building the tree, and every node. Run it alone.

#include "analytic.h"
#include "wall_distance.h"

#include "libmesh/libmesh.h"
#include "libmesh/node.h"
#include "libmesh/replicated_mesh.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <functional>
#include <string>
#include <vector>

using namespace meshgen;

namespace
{

double seconds(const std::function<void()> & work)
{
  const auto start = std::chrono::steady_clock::now();
  work();
  return std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
}

void time(const libMesh::Parallel::Communicator & comm, const std::string & what)
{
  double before = 0, nodes_before = 0;
  for (const unsigned int size : {1u, 2u, 4u})
    {
      libMesh::ReplicatedMesh mesh(comm);
      if (what == "hex8")
        build_shell(mesh, {1, 2, 32 * size, 1e-5}, 32 * size);
      else
        build_annulus(mesh, {1, 2, (what == "quad9" ? 128 : 256) * size, 1e-5}, (what == "quad9" ? 256 : 512) * size,
                      what == "quad9" ? libMesh::QUAD9 : libMesh::QUAD4);
      for (auto * node : mesh.node_ptr_range())
        {
          // about the x axis for the shell, about the z axis for the annulus
          const unsigned int a = what == "hex8" ? 1 : 0, b = a + 1;
          const double turn = 0.3 * (node->norm() - 1), x = (*node)(a), y = (*node)(b);
          (*node)(a) = x * std::cos(turn) - y * std::sin(turn), (*node)(b) = x * std::sin(turn) + y * std::cos(turn);
        }
      const double nodes = mesh.n_nodes(), sides = wall_sides(mesh, {wall_side}).size();
      double least = 1e30;
      for (int k = 0; k < 3; ++k)
        least = std::min(least, seconds([&] { wall_distance(mesh, {wall_side}); }));
      std::printf("%-6s %9.0f nodes %7.0f wall sides: %8.3f s, %6.2f us a node", what.c_str(), nodes, sides, least, 1e6 * least / nodes);
      if (before > 0)
        std::printf(", grows as N^%.2f", std::log(least / before) / std::log(nodes / nodes_before));
      if (size == 1)
        {
          FromWall tree, plain;
          tree = wall_distance(mesh, {wall_side});
          const double slow = seconds([&] { plain = wall_distance_plain(mesh, {wall_side}); });
          std::printf("; the plain search %.2f s, %s", slow,
                      tree.distance == plain.distance && tree.direction == plain.direction ? "the same to the bit" : "DIFFERENT");
        }
      std::printf("\n");
      std::fflush(stdout);
      before = least, nodes_before = nodes;
    }
}

} // namespace

int main(int argc, char ** argv)
{
  std::vector<std::string> what(argv + 1, argv + argc);
  if (what.empty())
    what = {"quad4", "quad9", "hex8"};
  for (const auto & w : what)
    if (w != "quad4" && w != "quad9" && w != "hex8")
      {
        std::fprintf(stderr, "usage: time_search [quad4 | quad9 | hex8 ...]\n");
        return 2;
      }
  libMesh::LibMeshInit init(1, argv);
  for (const auto & w : what)
    time(init.comm(), w);
}
