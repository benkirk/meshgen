// The generator's one Exodus II reader and one writer, for QUAD4, QUAD9 and HEX8.
//
// Both are libMesh's ExodusII_IO, the class the companion solver reads its meshes with. What is added here is what a
// mesh tool needs: a cell type the solver does not take is refused, and a mesh is returned as the file has it.

#ifndef MESHGEN_MESH_FILE_H
#define MESHGEN_MESH_FILE_H

#include "libmesh/libmesh_common.h"

#include <string>
#include <vector>

namespace libMesh
{
class Elem;
class MeshBase;
}

namespace meshgen
{

/// Throw std::runtime_error, naming the cell, if it is not a QUAD4, a QUAD9 or a HEX8.
void require_supported(const libMesh::Elem & cell);

/// A number at every node, under a name.
struct NodalField
{
  std::string name;
  std::vector<libMesh::Real> values; ///< by node number, as many as mesh.max_node_id()
};

/// Read `file` into `mesh`, which must be empty and held whole on every rank. The numbers of nodes and cells are the
/// file's. The mesh is NOT prepared for use: libMesh's prepare_for_use() deletes a node of no cell, and faults()
/// (faults.h) could then not report it. Look for faults first, then prepare the mesh if something is to be solved on it.
/// `fields`, if given, becomes the file's nodal fields, in the file's order, at its last time step; on one rank only.
void read_mesh(libMesh::MeshBase & mesh, const std::string & file, std::vector<NodalField> * fields = nullptr);

/// Write `mesh`, its blocks and side sets with their ids and names. The file's name must end in .e, .exo or .exd: the
/// solver takes no other for Exodus. A mesh with faults is written as it is. The file is netCDF-3 with 64-bit offsets, which
/// every libMesh with Exodus can open. `fields` go in with it, at one time step, time 0; on one rank only. Their names must differ
/// and have 1 to 32 letters: libMesh cuts a longer one, and mixes up two that are the same.
void write_mesh(const libMesh::MeshBase & mesh, const std::string & file, const std::vector<NodalField> & fields = {});

} // namespace meshgen

#endif
