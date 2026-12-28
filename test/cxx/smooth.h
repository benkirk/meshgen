// What the runs on smooth shapes share: the mesh sequence, meshes of a shape's upper half, nodal data as complex numbers.

#ifndef MESHGEN_TEST_SMOOTH_H
#define MESHGEN_TEST_SMOOTH_H

#include "columns.h"
#include "exact.h"

#include "libmesh/mesh_base.h"
#include "libmesh/node.h"
#include "libmesh/vector_value.h"

#include <cmath>
#include <vector>

inline constexpr libMesh::ElemType quads[] = {libMesh::QUAD4, libMesh::QUAD9};
inline constexpr int sizes[] = {24, 48, 96, 192}; // node spacings along the half body

inline const char * name(libMesh::ElemType type) { return type == libMesh::QUAD9 ? "biquadratic" : "bilinear"; }

inline std::vector<Complex> places(const libMesh::MeshBase & mesh)
{
  std::vector<Complex> X(mesh.n_nodes());
  for (const auto * n : mesh.node_ptr_range())
    X[n->id()] = plane(*n);
  return X;
}

inline std::vector<Complex> planes(const std::vector<libMesh::RealGradient> & g)
{
  std::vector<Complex> G;
  for (const auto & v : g)
    G.push_back(plane(v));
  return G;
}

/// Straight columns on a shape's upper half, from the nose to the rear.
template <class Shape>
meshgen::Columns half(libMesh::MeshBase & mesh, const Shape & shape, int across, int up, libMesh::ElemType type)
{
  std::vector<libMesh::Point> wall, outer;
  for (int i = 0; i <= across; ++i)
    {
      wall.push_back(space(shape.wall(double(i) / across)));
      outer.push_back(space(shape.outer(double(i) / across)));
    }
  return meshgen::build_columns(mesh, wall, outer, meshgen::fractions(up, 1e-5), type);
}

inline double order(double coarse, double fine) { return std::log2(coarse / fine); }

#endif
