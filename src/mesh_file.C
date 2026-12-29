#include "mesh_file.h"

#include "libmesh/elem.h"
#include "libmesh/enum_elem_type.h"
#include "libmesh/enum_to_string.h"
#include "libmesh/exodusII_io.h"
#include "libmesh/exodusII_io_helper.h"
#include "libmesh/mesh_base.h"
#include "libmesh/node.h"

#include <filesystem>
#include <set>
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

void require_one_rank(const libMesh::MeshBase & mesh, const std::string & file)
{
  if (mesh.n_processors() != 1)
    throw std::runtime_error(file + ": nodal fields are read and written on one rank");
}

void require_names(const std::vector<std::string> & names, const std::string & file)
{
  std::set<std::string> seen;
  for (const auto & name : names)
    if (name.empty())
      throw std::runtime_error(file + ": a nodal field without a name");
    else if (!seen.insert(name).second)
      throw std::runtime_error(file + ": two nodal fields are named " + name);
}

} // namespace

void require_supported(const libMesh::Elem & cell)
{
  if (cell.type() != libMesh::QUAD4 && cell.type() != libMesh::QUAD9 && cell.type() != libMesh::HEX8)
    throw std::runtime_error("cell " + std::to_string(cell.id()) + " is a " +
                             libMesh::Utility::enum_to_string(cell.type()) + ", not a QUAD4, QUAD9 or HEX8");
}

void read_mesh(libMesh::MeshBase & mesh, const std::string & file, std::vector<NodalField> * fields)
{
  require_exodus_name(file);
  // libMesh stops the whole program on a file it cannot open
  if (!std::filesystem::is_regular_file(file))
    throw std::runtime_error(file + ": no such file");
  if (mesh.n_nodes() != 0)
    throw std::runtime_error(file + ": the mesh to read into is not empty");
  mesh.allow_renumbering(false);
  libMesh::ExodusII_IO in(mesh);
  in.read(file);
  require_supported(mesh, file);
  mesh.cache_elem_data(); // it deletes nothing; without it the mesh is said to be of one dimension until prepared, and can not be written
  if (!fields)
    return;

  require_one_rank(mesh, file);
  const std::vector<std::string> names = in.get_nodal_var_names();
  require_names(names, file);
  const int last = in.get_num_time_steps();
  if (!names.empty() && last < 1)
    throw std::runtime_error(file + ": nodal fields are named, and there is no time step");
  fields->clear();
  auto & helper = in.get_exio_helper();
  for (const auto & name : names)
    {
      helper.read_nodal_var_values(name, last);
      NodalField field{name, std::vector<libMesh::Real>(mesh.max_node_id())};
      for (const auto * node : mesh.node_ptr_range())
        field.values[node->id()] = helper.nodal_var_values.at(node->id());
      fields->push_back(std::move(field));
    }
}

void write_mesh(const libMesh::MeshBase & mesh, const std::string & file, const std::vector<NodalField> & fields)
{
  require_exodus_name(file);
  require_supported(mesh, file);
  libMesh::ExodusII_IO out(mesh);
  out.set_hdf5_writing(false); // netCDF-3: not every libMesh can open a netCDF-4 file
  if (fields.empty())
    {
      out.write(file);
      return;
    }

  require_one_rank(mesh, file);
  std::vector<std::string> names;
  for (const auto & [name, values] : fields)
    {
      if (name.size() > 32)
        throw std::runtime_error(file + ": the nodal field's name " + name + " has more than 32 letters");
      if (values.size() != mesh.max_node_id())
        throw std::runtime_error(file + ": the nodal field " + name + " has " + std::to_string(values.size()) + " values for " +
                                 std::to_string(mesh.max_node_id()) + " nodes");
      names.push_back(name);
    }
  require_names(names, file);
  // node by node, the fields' values side by side
  std::vector<libMesh::Real> all;
  all.reserve(fields.size() * mesh.max_node_id());
  for (libMesh::dof_id_type n = 0; n < mesh.max_node_id(); ++n)
    for (const auto & field : fields)
      all.push_back(field.values[n]);
  out.write_nodal_data(file, all, names);
}

} // namespace meshgen
