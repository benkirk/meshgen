// The three cell types, each on its analytic shape.

#ifndef MESHGEN_TEST_SHAPES_H
#define MESHGEN_TEST_SHAPES_H

#include "analytic.h"

#include "libmesh/replicated_mesh.h"

inline constexpr libMesh::ElemType cell_types[] = {libMesh::QUAD4, libMesh::QUAD9, libMesh::HEX8};

inline void build(libMesh::MeshBase & mesh, libMesh::ElemType type, const meshgen::Layers & layers, unsigned int columns)
{
  if (type == libMesh::HEX8)
    meshgen::build_shell(mesh, layers, columns);
  else
    meshgen::build_annulus(mesh, layers, columns, type);
}

#endif
