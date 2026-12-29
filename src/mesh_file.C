#include "mesh_file.h"

#include "libmesh/elem.h"
#include "libmesh/enum_elem_type.h"
#include "libmesh/enum_to_string.h"
#include "libmesh/exodusII_io.h"
#include "libmesh/mesh_base.h"

#include <filesystem>
#include <stdexcept>

namespace meshgen
{

namespace
{

void require_exodus_name(const std::string & file)
{
  for (const char * end : {".e", ".exo", ".exd"})
    if (file.ends_with(end))
      return;
  throw std::runtime_error(file + ": the name of an Exodus file ends in .e, .exo or .exd");
}

void require_supported(const libMesh::MeshBase & mesh, const std::string & file)
{
  if (!mesh.is_serial())
    throw std::runtime_error(file + ": the mesh must be held whole on every rank");
  if (mesh.n_elem() == 0)
    throw std::runtime_error(file + ": a mesh of no cells");
  for (const auto * cell : mesh.element_ptr_range())
    meshgen::require_supported(*cell);
}

} // namespace

void require_supported(const libMesh::Elem & cell)
{
  if (cell.type() != libMesh::QUAD4 && cell.type() != libMesh::QUAD9 && cell.type() != libMesh::HEX8)
    throw std::runtime_error("cell " + std::to_string(cell.id()) + " is a " +
                             libMesh::Utility::enum_to_string(cell.type()) + ", not a QUAD4, QUAD9 or HEX8");
}

void read_mesh(libMesh::MeshBase & mesh, const std::string & file)
{
  require_exodus_name(file);
  // libMesh stops the whole program on a file it cannot open
  if (!std::filesystem::is_regular_file(file))
    throw std::runtime_error(file + ": no such file");
  if (mesh.n_nodes() != 0)
    throw std::runtime_error(file + ": the mesh to read into is not empty");
  mesh.allow_renumbering(false);
  libMesh::ExodusII_IO(mesh).read(file);
  require_supported(mesh, file);
}

void write_mesh(const libMesh::MeshBase & mesh, const std::string & file)
{
  require_exodus_name(file);
  require_supported(mesh, file);
  libMesh::ExodusII_IO out(mesh);
  out.set_hdf5_writing(false); // netCDF-3: not every libMesh can open a netCDF-4 file
  out.write(file);
}

} // namespace meshgen
