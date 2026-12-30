#include "field.h"

#include "faults.h"

#include "libmesh/boundary_info.h"
#include "libmesh/dense_matrix.h"
#include "libmesh/dense_vector.h"
#include "libmesh/dof_map.h"
#include "libmesh/elem.h"
#include "libmesh/enum_preconditioner_type.h"
#include "libmesh/enum_solver_type.h"
#include "libmesh/equation_systems.h"
#include "libmesh/fe.h"
#include "libmesh/linear_implicit_system.h"
#include "libmesh/linear_solver.h"
#include "libmesh/mesh_base.h"
#include "libmesh/node.h"
#include "libmesh/numeric_vector.h"
#include "libmesh/petsc_linear_solver.h"
#include "libmesh/petsc_solver_exception.h"
#include "libmesh/quadrature_gauss.h"
#include "libmesh/sparse_matrix.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <string>

namespace meshgen
{

using libMesh::dof_id_type;
using libMesh::Point;
using libMesh::Real;
using libMesh::RealGradient;

namespace
{

/// The nodes whose value is given, with it. Two side sets that meet must agree there.
std::map<dof_id_type, Real> given_nodes(const libMesh::MeshBase & mesh,
                                        const std::map<libMesh::boundary_id_type, SideValue> & values)
{
  std::map<dof_id_type, Real> given;
  std::map<libMesh::boundary_id_type, bool> seen;
  for (const auto & [cell, side, set] : mesh.get_boundary_info().build_side_list())
    {
      const auto value = values.find(set);
      if (value == values.end())
        continue;
      seen[set] = true;
      const auto & e = mesh.elem_ref(cell);
      for (const auto n : e.nodes_on_side(side))
        {
          const Real v = value->second(e.point(n));
          const auto [at, is_new] = given.emplace(e.node_id(n), v);
          if (!is_new && !(std::abs(at->second - v) <= 1e-12 * std::max(Real(1), std::abs(v))))
            throw std::invalid_argument("node " + std::to_string(e.node_id(n)) + " is given two values");
        }
    }
  for (const auto & [set, value] : values)
    if (!seen[set])
      throw std::invalid_argument("the mesh has no side set " + std::to_string(set));
  if (given.empty())
    throw std::invalid_argument("a field needs its value on at least one side set");
  return given;
}

/// The parts of a cell's edge that lie in some side sets, with n . along at their quadrature points; `along` is by node number, and n itself if it is empty.
class Sides
{
public:
  Sides(const libMesh::MeshBase & mesh, const std::vector<libMesh::boundary_id_type> & sets, const std::vector<Point> & along, const libMesh::FEType & type)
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
    std::vector<Real> values(cell.n_nodes());
    for (const auto side : at->second)
      {
        fe->reinit(&cell, side);
        for (unsigned int q = 0; q < points.n_points(); ++q)
          {
            Point there;
            for (unsigned int a = 0; a < cell.n_nodes(); ++a)
              {
                values[a] = fe->get_phi()[a][q];
                if (!along.empty())
                  there += along[cell.node_id(a)] * values[a];
              }
            f(fe->get_JxW()[q], along.empty() ? Real(1) : fe->get_normals()[q] * there, values);
          }
        next();
      }
  }

private:
  const std::vector<Point> & along;
  std::unique_ptr<libMesh::FEBase> fe;
  libMesh::QGauss points;
  std::map<dof_id_type, std::vector<unsigned int>> of;
};

/// The slope at place `at` of the polynomial through values at 0, 1, 2 ... n - 1, for n = 3 or 5: its weights.
std::array<Real, 5> slope_weights(unsigned int n, unsigned int at)
{
  static constexpr Real three[2][3] = {{-1.5, 2, -0.5}, {-0.5, 0, 0.5}};
  static constexpr Real five[3][5] = {{-25. / 12, 4, -3, 4. / 3, -0.25},
                                      {-0.25, -5. / 6, 1.5, -0.5, 1. / 12},
                                      {1. / 12, -2. / 3, 0, 2. / 3, -1. / 12}};
  const bool back = at > n / 2; // the rest are these from the other end, with their signs changed
  const unsigned int row = back ? n - 1 - at : at;
  std::array<Real, 5> w{};
  for (unsigned int k = 0; k < n; ++k)
    {
      const unsigned int c = back ? n - 1 - k : k;
      w[k] = (back ? -1 : 1) * (n == 3 ? three[row][c] : five[row][c]);
    }
  return w;
}

/// d/di of f, at i, over n places; f may be asked for places from `low` to `high`, both included.
template <class F>
auto slope(const F & f, int i, int low, int high, int n)
{
  const int start = std::clamp(i - n / 2, low, high - n + 1);
  const auto w = slope_weights(n, i - start);
  auto sum = f(start) * w[0];
  for (int k = 1; k < n; ++k)
    sum += f(start + k) * w[k];
  return sum;
}

/// Ask `solver` for conjugate gradients with hypre's multigrid, as chosen in experiments/eikonal/REPORT.md. PETSc takes hypre's settings as options only: they
/// go into a list of their own, read here and dropped, so that no later solve sees them. The command line is read when the system is solved, after this.
void ask_for_multigrid(libMesh::LinearSolver<libMesh::Number> & solver)
{
  using libMesh::libmesh_ignore; // LibmeshPetscCall2 needs it
  solver.set_solver_type(libMesh::CG);
  solver.set_preconditioner_type(libMesh::AMG_PRECOND);
  auto * petsc = dynamic_cast<libMesh::PetscLinearSolver<libMesh::Number> *>(&solver);
  if (!petsc)
    throw std::runtime_error("multigrid is asked of PETSc, and libMesh's solver here is another");
  const auto & comm = solver.comm();
  PC pc;
  PetscOptions own;
  LibmeshPetscCall2(comm, KSPGetPC(petsc->ksp(), &pc));
  LibmeshPetscCall2(comm, PetscOptionsCreate(&own));
  for (const auto & [name, value] : {std::pair{"-pc_hypre_boomeramg_coarsen_type", "HMIS"}, {"-pc_hypre_boomeramg_interp_type", "ext+i"},
                                     {"-pc_hypre_boomeramg_P_max", "4"}, {"-pc_hypre_boomeramg_strong_threshold", "0.5"}})
    LibmeshPetscCall2(comm, PetscOptionsSetValue(own, name, value));
  LibmeshPetscCall2(comm, PetscOptionsPush(own));
  LibmeshPetscCall2(comm, PCSetFromOptions(pc));
  LibmeshPetscCall2(comm, PetscOptionsPop());
  LibmeshPetscCall2(comm, PetscOptionsDestroy(&own));
}

} // namespace

std::vector<Real> solve_laplace(libMesh::MeshBase & mesh, const std::map<libMesh::boundary_id_type, SideValue> & values,
                                const Source & source, Solver how, Real decay, const Leaving & leaving)
{
  if (!(decay >= 0 && std::isfinite(decay)))
    throw std::invalid_argument("a field's decay is a number, 0 or more");
  if (!std::isfinite(leaving.rate))
    throw std::invalid_argument("the rate at which a field leaves is a number");
  for (const auto set : leaving.sides)
    if (values.count(set))
      throw std::invalid_argument("side set " + std::to_string(set) + " is given a value and a slope");
  if (mesh.n_processors() != 1)
    throw std::runtime_error("the field is solved on one rank");
  if (!mesh.is_prepared())
    throw std::invalid_argument("the mesh to solve on is not prepared for use");
  const libMesh::Elem * first = nullptr; // looked up once: where cells were deleted, elements_begin() steps over every empty place, each time
  for (const auto * cell : mesh.element_ptr_range())
    if (first = first ? first : cell; cell->type() != first->type())
      throw std::invalid_argument("the mesh to solve on has cells of more than one type");
    else if (!(scaled_jacobian(*cell) > 0))
      throw std::invalid_argument("cell " + std::to_string(cell->id()) + " is flat or turned over");
  const auto given = given_nodes(mesh, values);

  libMesh::EquationSystems systems(mesh);
  auto & system = systems.add_system<libMesh::LinearImplicitSystem>("field");
  const bool quadratic = (*mesh.elements_begin())->default_order() == libMesh::SECOND;
  const unsigned int v = system.add_variable("phi", quadratic ? libMesh::SECOND : libMesh::FIRST, libMesh::LAGRANGE);
  systems.init();
  const auto dof = [&](const libMesh::Node & node) { return node.dof_number(system.number(), v, 0); };

  const auto type = system.variable_type(v);
  const unsigned int dim = mesh.mesh_dimension();
  const auto fe = libMesh::FEBase::build(dim, type);
  libMesh::QGauss points(dim, type.default_quadrature_order());
  fe->attach_quadrature_rule(&points);
  const auto & weight = fe->get_JxW();
  const auto & grad = fe->get_dphi();
  const auto * shape = source || decay > 0 ? &fe->get_phi() : nullptr; // asked for only if used
  const auto * place = source ? &fe->get_xyz() : nullptr;
  std::unique_ptr<Sides> sides;
  if (!leaving.sides.empty())
    sides = std::make_unique<Sides>(mesh, leaving.sides, leaving.along, type);
  libMesh::DenseMatrix<Real> K;
  libMesh::DenseVector<Real> F;
  for (const auto * cell : mesh.active_local_element_ptr_range())
    {
      fe->reinit(cell);
      const unsigned int n = cell->n_nodes();
      std::vector<dof_id_type> dofs;
      for (const auto & node : cell->node_ref_range())
        dofs.push_back(dof(node));
      K.resize(n, n);
      F.resize(n);
      for (unsigned int q = 0; q < points.n_points(); ++q)
        for (unsigned int a = 0; a < n; ++a)
          for (unsigned int b = 0; b < n; ++b)
            K(a, b) += weight[q] * (grad[a][q] * grad[b][q]);
      if (decay > 0)
        for (unsigned int q = 0; q < points.n_points(); ++q)
          for (unsigned int a = 0; a < n; ++a)
            for (unsigned int b = 0; b < n; ++b)
              K(a, b) += weight[q] * decay * ((*shape)[a][q] * (*shape)[b][q]);
      if (sides)
        sides->each(*cell, [&](Real part, Real out, const std::vector<Real> & at) {
          for (unsigned int a = 0; a < n; ++a)
            for (unsigned int b = 0; b < n; ++b)
              K(a, b) += part * leaving.rate * out * (at[a] * at[b]);
        }, [] {});
      if (source)
        for (unsigned int q = 0; q < points.n_points(); ++q)
          {
            const Real s = weight[q] * source((*place)[q]);
            for (unsigned int a = 0; a < n; ++a)
              F(a) += s * (*shape)[a][q];
          }
      // a node whose value is given: known to the others, and an equation of its own
      for (unsigned int b = 0; b < n; ++b)
        if (const auto at = given.find(cell->node_id(b)); at != given.end())
          {
            const Real size = K(b, b);
            for (unsigned int a = 0; a < n; ++a)
              {
                F(a) -= K(a, b) * at->second;
                K(a, b) = K(b, a) = 0;
              }
            K(b, b) = size;
            F(b) = size * at->second;
          }
      system.matrix->add_matrix(K, dofs);
      system.rhs->add_vector(F, dofs);
    }
  system.matrix->close();
  system.rhs->close();

  auto & solver = *system.get_linear_solver();
  if (how == Solver::multigrid)
    {
      ask_for_multigrid(solver);
      // a field that decays is wanted where it is smallest too: its own tolerance, by the same report
      solver.solve(*system.matrix, *system.solution, *system.rhs, decay > 0 ? 1e-40 : quadratic ? 1e-13 : 1e-10, 1000);
    }
  else
    {
      // a factorisation, and a step or two of GMRES that takes out its round-off
      solver.set_solver_type(libMesh::GMRES);
      solver.set_preconditioner_type(libMesh::LU_PRECOND);
      solver.solve(*system.matrix, *system.solution, *system.rhs, 1e-13, 50);
    }
  if (solver.get_converged_reason() < 0)
    throw std::runtime_error("the field's linear system was not solved");
  system.solution->close();

  std::vector<Real> phi(mesh.max_node_id());
  for (const auto * node : mesh.node_ptr_range())
    phi[node->id()] = (*system.solution)(dof(*node));
  for (const auto & [node, value] : given)
    phi[node] = value;
  return phi;
}

std::vector<Real> solve_field(libMesh::MeshBase & mesh, const std::vector<libMesh::boundary_id_type> & wall,
                              const std::vector<libMesh::boundary_id_type> & outer, Solver solver)
{
  if (wall.empty() || outer.empty())
    throw std::invalid_argument("a field needs a side set for the wall and one for the outer side");
  std::map<libMesh::boundary_id_type, SideValue> values;
  for (const auto set : wall)
    values[set] = [](const Point &) { return 0; };
  for (const auto set : outer)
    if (std::find(wall.begin(), wall.end(), set) != wall.end())
      throw std::invalid_argument("side set " + std::to_string(set) + " is named as the wall and as the outer side");
    else
      values[set] = [](const Point &) { return 1; };
  return solve_laplace(mesh, values, {}, solver);
}

std::vector<Real> solve_poisson(libMesh::MeshBase & mesh, const std::vector<libMesh::boundary_id_type> & wall, Solver solver)
{
  std::map<libMesh::boundary_id_type, SideValue> values;
  for (const auto set : wall)
    values[set] = [](const Point &) { return 0; };
  return solve_laplace(mesh, values, [](const Point &) { return 1; }, solver);
}

std::vector<Real> solve_smoothed(libMesh::MeshBase & mesh, Real e, const std::vector<libMesh::boundary_id_type> & wall, Solver solver,
                                 const std::vector<libMesh::boundary_id_type> & outer, const std::vector<Point> & direction)
{
  if (!(e > 0))
    throw std::invalid_argument("the smoothing's length must be over 0");
  if (outer.empty() && !direction.empty())
    throw std::invalid_argument("a direction is given and no outer side to use it on");
  std::map<libMesh::boundary_id_type, SideValue> values;
  for (const auto set : wall)
    values[set] = [](const Point &) { return 1; };
  // w = exp(-d/e), so dw/dn = -(dd/dn) w / e
  return solve_laplace(mesh, values, {}, solver, 1 / (e * e), {outer, direction, 1 / e});
}

ComingIn coming_in(const libMesh::MeshBase & mesh, const std::vector<libMesh::boundary_id_type> & outer, const std::vector<Point> & direction)
{
  if (direction.empty())
    throw std::invalid_argument("no direction to look at");
  const bool quadratic = (*mesh.elements_begin())->default_order() == libMesh::SECOND;
  Sides sides(mesh, outer, direction, libMesh::FEType(quadratic ? libMesh::SECOND : libMesh::FIRST, libMesh::LAGRANGE));
  ComingIn found;
  for (const auto * cell : mesh.active_local_element_ptr_range())
    {
      Real least = 1;
      sides.each(*cell, [&](Real, Real out, const std::vector<Real> &) { least = std::min(least, out); },
                 [&] {
                   ++found.sides;
                   found.inward += least < -1e-12;
                   found.least = std::min(found.least, least);
                   least = 1;
                 });
    }
  return found;
}

std::vector<RealGradient> nodal_gradient(const libMesh::MeshBase & mesh, const Columns & columns,
                                         const std::vector<Real> & phi, Beyond first, Beyond last,
                                         const std::vector<unsigned int> & breaks)
{
  const int across = columns.across, up = columns.up;
  const int n = (*mesh.elements_begin())->type() == libMesh::QUAD9 ? 5 : 3, reach = n / 2;
  if (mesh.mesh_dimension() != 2 || mesh.n_nodes() != dof_id_type(across) * up || phi.size() != mesh.n_nodes())
    throw std::invalid_argument("the field, the mesh and its columns do not match");
  if (across < n || up < n)
    throw std::invalid_argument("too few columns or layers to take a gradient");
  if (columns.closed && (first != Beyond::nothing || last != Beyond::nothing))
    throw std::invalid_argument("a closed mesh has no first or last column");

  // the node's place, and the field there, at any i: beyond an end, those of the image
  const auto place = [&](int i, int j) -> const Point & { return mesh.point(columns.node(i, j)); };
  const auto mirror = [&](int i) { return i < 0 ? -i : 2 * (across - 1) - i; };
  const auto outside = [&](int i) { return i < 0 || i >= across; };
  const auto point = [&](int i, int j) -> Point {
    if (columns.closed)
      return place((i + across) % across, j); // from one turn before to one after
    if (!outside(i))
      return place(i, j);
    const int end = i < 0 ? 0 : across - 1;
    const Point & foot = place(end, 0);
    const Point along = (place(end, up - 1) - foot).unit(), from = place(mirror(i), j) - foot;
    return foot + along * (2 * (from * along)) - from;
  };
  const auto value = [&](int i, int j) -> Real {
    const auto at = [&](int k) { return phi[columns.node(k, j)]; };
    if (columns.closed)
      return at((i + across) % across);
    if (!outside(i))
      return at(i);
    const bool even = (i < 0 ? first : last) == Beyond::mirrored;
    return even ? at(mirror(i)) : 2 * at(i < 0 ? 0 : across - 1) - at(mirror(i));
  };
  const int low = columns.closed ? -across : first != Beyond::nothing ? -reach : 0,
            high = columns.closed ? 2 * across - 1 : across - 1 + (last != Beyond::nothing ? reach : 0);

  // the places a difference at column i may use on one side of it and the other: the same, unless i is a break
  const auto reaches = [&](int i) {
    std::array<std::array<int, 2>, 2> r{{{low, high}, {low, high}}};
    for (const int b : breaks)
      for (const int k : {b - across, b, b + across})
        if (k == b || columns.closed)
          {
            if (k < i)
              r[0][0] = std::max(r[0][0], k), r[1][0] = std::max(r[1][0], k);
            else if (k > i)
              r[0][1] = std::min(r[0][1], k), r[1][1] = std::min(r[1][1], k);
            else
              r[0][1] = r[1][0] = i;
          }
    return r;
  };

  std::vector<RealGradient> gradient(mesh.n_nodes());
  for (int i = 0; i < across; ++i)
    {
      auto sides = reaches(i);
      if (sides[0][0] == i) // a break at the very end has one side
        sides[0] = sides[1];
      if (sides[1][1] == i)
        sides[1] = sides[0];
      for (const auto & side : sides)
        if (side[1] - side[0] < n - 1)
          throw std::invalid_argument("too few columns between two breaks to take a gradient");
      for (int j = 0; j < up; ++j)
        {
          const auto on = [&](const std::array<int, 2> & side) {
            const Point a = slope([&](int k) { return point(k, j); }, i, side[0], side[1], n),
                        b = slope([&](int k) { return point(i, k); }, j, 0, up - 1, n);
            const Real pa = slope([&](int k) { return value(k, j); }, i, side[0], side[1], n),
                       pb = slope([&](int k) { return value(i, k); }, j, 0, up - 1, n);
            const Real det = a(0) * b(1) - a(1) * b(0);
            return RealGradient((pa * b(1) - pb * a(1)) / det, (pb * a(0) - pa * b(0)) / det);
          };
          auto & g = gradient[columns.node(i, j)];
          g = on(sides[0]);
          if (sides[1] != sides[0])
            g = (g + on(sides[1])) * Real(0.5);
        }
    }
  return gradient;
}

} // namespace meshgen
