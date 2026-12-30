// The integrals over side sets that the solves share (field.C, nonlinear.C). Internal to src/.

#ifndef MESHGEN_SIDES_H
#define MESHGEN_SIDES_H

#include "libmesh/boundary_info.h"
#include "libmesh/elem.h"
#include "libmesh/fe.h"
#include "libmesh/mesh_base.h"
#include "libmesh/quadrature_gauss.h"

#include <algorithm>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace meshgen
{

/// The parts of a cell's edge that lie in some side sets, with n . along at their quadrature points; `along` is by node number, and n itself if it is empty.
class Sides
{
public:
  Sides(const libMesh::MeshBase & mesh, const std::vector<libMesh::boundary_id_type> & sets, const std::vector<libMesh::Point> & along, const libMesh::FEType & type)
      : along(along), fe(libMesh::FEBase::build(mesh.mesh_dimension(), type)), points(mesh.mesh_dimension() - 1, type.default_quadrature_order())
  {
    if (!along.empty() && along.size() != mesh.max_node_id())
      throw std::invalid_argument("the direction and the mesh do not match");
    fe->attach_quadrature_rule(&points);
    fe->get_JxW(), fe->get_phi(), fe->get_normals();
    std::map<libMesh::boundary_id_type, bool> seen;
    for (const auto & [cell, side, set] : mesh.get_boundary_info().build_side_list())
      if (std::find(sets.begin(), sets.end(), set) != sets.end())
        {
          seen[set] = true;
          auto & its = of[cell];
          if (std::find(its.begin(), its.end(), side) == its.end()) // a side in two of the sets counts once
            its.push_back(side);
        }
    for (const auto set : sets)
      if (!seen[set])
        throw std::invalid_argument("the mesh has no side set " + std::to_string(set));
  }

  /// f(weight, n . along, the values there of the cell's functions, by function) for each point of each side of `cell`, and next() after each side
  template <class F, class Next>
  void each(const libMesh::Elem & cell, const F & f, const Next & next)
  {
    const auto at = of.find(cell.id());
    if (at == of.end())
      return;
    std::vector<libMesh::Real> values(cell.n_nodes());
    for (const auto side : at->second)
      {
        fe->reinit(&cell, side);
        for (unsigned int q = 0; q < points.n_points(); ++q)
          {
            libMesh::Point there;
            for (unsigned int a = 0; a < cell.n_nodes(); ++a)
              {
                values[a] = fe->get_phi()[a][q];
                if (!along.empty())
                  there += along[cell.node_id(a)] * values[a];
              }
            f(fe->get_JxW()[q], along.empty() ? libMesh::Real(1) : fe->get_normals()[q] * there, values);
          }
        next();
      }
  }

private:
  const std::vector<libMesh::Point> & along;
  std::unique_ptr<libMesh::FEBase> fe;
  libMesh::QGauss points;
  std::map<libMesh::dof_id_type, std::vector<unsigned int>> of;
};

} // namespace meshgen

#endif
