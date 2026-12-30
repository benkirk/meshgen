// The three cell types, each on its analytic shape; and a ring and a shell between radii 1 and 2 that are less kind to an error.

#ifndef MESHGEN_TEST_SHAPES_H
#define MESHGEN_TEST_SHAPES_H

#include "analytic.h"
#include "columns.h"
#include "exact.h"

#include "libmesh/mesh_generation.h"
#include "libmesh/node.h"
#include "libmesh/replicated_mesh.h"

#include <cmath>
#include <vector>

inline constexpr libMesh::ElemType cell_types[] = {libMesh::QUAD4, libMesh::QUAD9, libMesh::HEX8};

inline void build(libMesh::MeshBase & mesh, libMesh::ElemType type, const meshgen::Layers & layers, unsigned int columns)
{
  if (type == libMesh::HEX8)
    meshgen::build_shell(mesh, layers, columns);
  else
    meshgen::build_annulus(mesh, layers, columns, type);
}

/// `up` layers that grow by one law, so that each mesh halves the one before. For HEX8 a sixth of a shell, `n` cells each way along the wall, whose ends lie along the
/// radius. For the others a whole ring of `n` node spacings, its columns turned by 0.3 radians on the way out so that the cells are askew.
inline void build_uneven(libMesh::MeshBase & mesh, libMesh::ElemType type, int n, int up)
{
  using libMesh::Point;
  const auto height = [&](int j) { return std::expm1(2. * j / up) / std::expm1(2.); };
  if (type == libMesh::HEX8)
    {
      meshgen::build_shell(mesh, {1, 2, unsigned(up)}, n);
      for (auto * node : mesh.node_ptr_range())
        static_cast<Point &>(*node) *= (1 + height(std::lround((node->norm() - 1) * up))) / node->norm();
      return;
    }
  std::vector<Point> in, out;
  std::vector<libMesh::Real> heights;
  for (int i = 0; i < n; ++i)
    in.push_back(space(std::polar(1., -2 * pi * i / n))), out.push_back(in.back() * 2);
  for (int j = 0; j <= up; ++j)
    heights.push_back(j == up ? 1 : height(j));
  meshgen::build_columns(mesh, in, out, heights, type, true);
  for (auto * node : mesh.node_ptr_range())
    static_cast<Point &>(*node) = space(plane(*node) * std::polar(1., 0.3 * (node->norm() - 1)));
}

/// Over a flat wall, side set 0, from height 1 to 2, `n` node spacings along it and `up` even layers, both waved inside so that the cells are askew. The ends stay straight and upright.
inline void build_waved(libMesh::UnstructuredMesh & mesh, libMesh::ElemType type, int n, int up)
{
  const bool solid = type == libMesh::HEX8;
  const int per_cell = type == libMesh::QUAD9 ? 2 : 1;
  if (solid)
    libMesh::MeshTools::Generation::build_cube(mesh, n, n, up, 0, 1, 0, 1, 1, 2, type);
  else
    libMesh::MeshTools::Generation::build_square(mesh, n / per_cell, up / per_cell, 0, 1, 1, 2, type);
  for (auto * node : mesh.node_ptr_range())
    {
      auto & p = *node;
      const double wave = std::sin(pi * p(0)), h = p(solid ? 2 : 1) - 1;
      p(0) += 0.15 * wave * h, p(solid ? 2 : 1) += 0.1 * wave * std::sin(pi * h);
    }
}

/// The same over a wall at height 0, its top tilted and its ends leaning over: the top rises by `rise` along the wall and, in 3D, by 0.3 across it, and both ends go over to the right by `lean` for each
/// unit of height. All its sides stay straight or flat, so that d = y is a distance that leaves by some of them and comes in by the right end.
inline void build_tilted(libMesh::UnstructuredMesh & mesh, libMesh::ElemType type, int n, int up, double rise, double lean)
{
  build_waved(mesh, type, n, up);
  const int high = type == libMesh::HEX8 ? 2 : 1;
  for (auto * node : mesh.node_ptr_range())
    {
      auto & p = *node;
      p(high) = (p(high) - 1) * (1 + rise * p(0) + (high == 2 ? 0.3 * p(1) : 0));
      p(0) += lean * p(high);
    }
}

#endif
