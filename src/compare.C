#include "compare.h"

#include "libmesh/boundary_info.h"
#include "libmesh/elem.h"
#include "libmesh/mesh_base.h"
#include "libmesh/node.h"

#include <algorithm>
#include <bit>
#include <cstdint>
#include <iterator>
#include <sstream>

namespace meshgen
{

using libMesh::dof_id_type;
using libMesh::Real;

namespace
{

template <class... Parts>
std::string text(const Parts &... parts)
{
  std::ostringstream out;
  out.precision(17);
  (out << ... << parts);
  return out.str();
}

bool same_bits(const libMesh::Point & p, const libMesh::Point & q)
{
  for (unsigned int k = 0; k < 3; ++k)
    if (std::bit_cast<std::uint64_t>(p(k)) != std::bit_cast<std::uint64_t>(q(k)))
      return false;
  return true;
}

bool same_cell(const libMesh::Elem & e, const libMesh::Elem & f)
{
  if (e.type() != f.type() || e.subdomain_id() != f.subdomain_id())
    return false;
  for (unsigned int n = 0; n < e.n_nodes(); ++n)
    if (e.node_id(n) != f.node_id(n))
      return false;
  return true;
}

} // namespace

std::vector<std::string> differences(const libMesh::MeshBase & a, const libMesh::MeshBase & b)
{
  std::vector<std::string> said;
  if (a.mesh_dimension() != b.mesh_dimension())
    said.push_back(text("dimension ", a.mesh_dimension(), " and ", b.mesh_dimension()));
  if (a.n_nodes() != b.n_nodes())
    said.push_back(text(a.n_nodes(), " and ", b.n_nodes(), " nodes"));
  if (a.n_elem() != b.n_elem())
    said.push_back(text(a.n_elem(), " and ", b.n_elem(), " cells"));

  // the nodes and cells that both have, by number
  std::size_t moved = 0;
  Real furthest = -1; // a node may differ in its bits and be at no distance: 0 and -0
  const libMesh::Node * worst = nullptr;
  for (const auto * n : a.node_ptr_range())
    if (const auto * m = b.query_node_ptr(n->id()); m && !same_bits(*n, *m))
      {
        ++moved;
        if (const Real d = (*n - *m).norm(); !(d <= furthest)) // so that what is not a number is shown too
          furthest = d, worst = n;
      }
  if (moved)
    said.push_back(text(moved, " nodes differ, by at most ", furthest, ": node ", worst->id(), " at (", (*worst)(0), ", ", (*worst)(1), ", ",
                        (*worst)(2), ")"));

  std::size_t changed = 0;
  dof_id_type first = 0;
  for (const auto * e : a.element_ptr_range())
    if (const auto * f = b.query_elem_ptr(e->id()); f && !same_cell(*e, *f))
      if (changed++ == 0)
        first = e->id();
  if (changed)
    said.push_back(text(changed, " cells differ in type, block or nodes, the first of them cell ", first));

  auto s = a.get_boundary_info().build_side_list(), t = b.get_boundary_info().build_side_list();
  std::sort(s.begin(), s.end()), std::sort(t.begin(), t.end());
  for (const bool here : {true, false})
    {
      decltype(s) only;
      const auto & one = here ? s : t, & other = here ? t : s;
      std::set_difference(one.begin(), one.end(), other.begin(), other.end(), std::back_inserter(only));
      if (!only.empty())
        said.push_back(text(only.size(), " sides are in a side set of the ", here ? "first" : "second", " mesh only, the first of them side ",
                            std::get<1>(only[0]), " of cell ", std::get<0>(only[0]), " in set ", std::get<2>(only[0])));
    }
  if (a.get_boundary_info().get_sideset_name_map() != b.get_boundary_info().get_sideset_name_map())
    said.push_back("the side sets' names differ");
  if (a.get_subdomain_name_map() != b.get_subdomain_name_map())
    said.push_back("the blocks' names differ");
  return said;
}

} // namespace meshgen
