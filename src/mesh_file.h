// The generator's one Exodus II reader and one writer, for QUAD4, QUAD9 and HEX8.
//
// Both are libMesh's ExodusII_IO, the class the companion solver reads its meshes with. What is added here is what a
// mesh tool needs: a cell type the solver does not take is refused, and a mesh is returned as the file has it.

#ifndef MESHGEN_MESH_FILE_H
#define MESHGEN_MESH_FILE_H

#include <string>

namespace libMesh
{
class Elem;
class MeshBase;
}

namespace meshgen
{

/// Throw std::runtime_error, naming the cell, if it is not a QUAD4, a QUAD9 or a HEX8.
void require_supported(const libMesh::Elem & cell);

/// Read `file` into `mesh`, which must be empty and held whole on every rank. The numbers of nodes and cells are the
/// file's. The mesh is NOT prepared for use: libMesh's prepare_for_use() deletes a node of no cell, and faults()
/// (faults.h) could then not report it. Look for faults first, then prepare the mesh if something is to be solved on it.
void read_mesh(libMesh::MeshBase & mesh, const std::string & file);

/// Write `mesh`, its blocks and side sets with their ids and names. The file's name must end in .e, .exo or .exd: the
/// solver takes no other for Exodus. A mesh with faults is written as it is. The file is netCDF-3 with 64-bit offsets, which
/// every libMesh with Exodus can open.
void write_mesh(const libMesh::MeshBase & mesh, const std::string & file);

} // namespace meshgen

#endif
