#include "nonlinear.h"

#include "faults.h"
#include "multigrid.h"
#include "sides.h"

#include "libmesh/dense_matrix.h"
#include "libmesh/dense_vector.h"
#include "libmesh/dof_map.h"
#include "libmesh/equation_systems.h"
#include "libmesh/node.h"
#include "libmesh/nonlinear_implicit_system.h"
#include "libmesh/nonlinear_solver.h"
#include "libmesh/numeric_vector.h"
#include "libmesh/petsc_nonlinear_solver.h"
#include "libmesh/petsc_solver_exception.h"
#include "libmesh/sparse_matrix.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <numeric>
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

/// The equation's miss and its matrix, cell by cell: with v each of the cell's functions, the integral of k grad u . grad v + b v, less that of k (n . direction) v over the outer sides.
class Equation : public libMesh::NonlinearImplicitSystem::ComputeResidualandJacobian
{
public:
  Equation(const libMesh::MeshBase & mesh, const libMesh::NonlinearImplicitSystem & system, const std::function<Law(Real, Real)> & law, std::vector<char> on_wall,
           const std::vector<libMesh::boundary_id_type> & outer, const std::vector<Point> & direction)
      : mesh(mesh), system(system), law(law), on_wall(std::move(on_wall)), type(system.variable_type(0u)), fe(libMesh::FEBase::build(mesh.mesh_dimension(), type)),
        points(mesh.mesh_dimension(), type.default_quadrature_order())
  {
    fe->attach_quadrature_rule(&points);
    fe->get_JxW(), fe->get_phi(), fe->get_dphi();
    if (!outer.empty())
      sides = std::make_unique<Sides>(mesh, outer, direction, type);
  }

  dof_id_type dof(const libMesh::Node & node) const { return node.dof_number(system.number(), 0, 0); }

  void residual_and_jacobian(const libMesh::NumericVector<Real> & u, libMesh::NumericVector<Real> * miss, libMesh::SparseMatrix<Real> * matrix, libMesh::NonlinearImplicitSystem &) override
  {
    if (miss)
      miss->zero();
    if (matrix)
      matrix->zero();
    libMesh::DenseMatrix<Real> K;
    libMesh::DenseVector<Real> F;
    std::vector<dof_id_type> dofs;
    std::vector<Real> at;
    const auto & weight = fe->get_JxW();
    const auto & shape = fe->get_phi();
    const auto & grad = fe->get_dphi();
    for (const auto * cell : mesh.active_local_element_ptr_range())
      {
        fe->reinit(cell);
        const unsigned int n = cell->n_nodes();
        dofs.clear(), at.clear();
        for (const auto & node : cell->node_ref_range())
          dofs.push_back(dof(node)), at.push_back(u(dofs.back()));
        K.resize(n, n), F.resize(n);
        for (unsigned int q = 0; q < points.n_points(); ++q)
          {
            Real value = 0;
            RealGradient g;
            for (unsigned int a = 0; a < n; ++a)
              value += at[a] * shape[a][q], g += grad[a][q] * at[a];
            const Law l = law(value, g.norm_sq());
            for (unsigned int a = 0; a < n; ++a)
              {
                const Real along = grad[a][q] * g;
                F(a) += weight[q] * (l.k * along + l.b * shape[a][q]);
                for (unsigned int b = 0; matrix && b < n; ++b)
                  {
                    const Real more = 2 * (g * grad[b][q]); // what s changes by
                    K(a, b) += weight[q] * (l.k * (grad[a][q] * grad[b][q]) + (l.k_u * shape[b][q] + l.k_s * more) * along + (l.b_u * shape[b][q] + l.b_s * more) * shape[a][q]);
                  }
              }
          }
        if (sides)
          sides->each(*cell, [&](Real part, Real out, const std::vector<Real> & values) {
            Real value = 0;
            for (unsigned int a = 0; a < n; ++a)
              value += at[a] * values[a];
            const Law l = law(value, 1);
            for (unsigned int a = 0; a < n; ++a)
              {
                F(a) -= part * l.k * out * values[a];
                for (unsigned int b = 0; matrix && b < n; ++b)
                  K(a, b) -= part * l.k_u * out * values[a] * values[b];
              }
          }, [] {});
        for (unsigned int a = 0; a < n; ++a) // the wall's nodes: u = 0, an equation of its own, of the size of the others'
          if (on_wall[cell->node_id(a)])
            {
              const Real size = cell->volume();
              F(a) = size * at[a];
              for (unsigned int b = 0; b < n; ++b)
                K(a, b) = 0;
              K(a, a) = size;
            }
        if (miss)
          miss->add_vector(F, dofs);
        if (matrix)
          matrix->add_matrix(K, dofs);
      }
    if (miss)
      miss->close();
    if (matrix)
      matrix->close();
  }

  /// How small a miss is none, with u at the nodes: 1e-12 of what a source of 1 would leave, and what rounding leaves of the terms that cancel, which is more where cells are thin and k is large.
  Real nothing(const std::vector<Real> & u) const
  {
    std::vector<Real> one(mesh.max_node_id()), terms(mesh.max_node_id());
    const auto & weight = fe->get_JxW();
    const auto & shape = fe->get_phi();
    const auto & grad = fe->get_dphi();
    for (const auto * cell : mesh.active_local_element_ptr_range())
      {
        fe->reinit(cell);
        const unsigned int n = cell->n_nodes();
        for (unsigned int q = 0; q < points.n_points(); ++q)
          {
            Real value = 0;
            RealGradient g;
            for (unsigned int a = 0; a < n; ++a)
              value += u[cell->node_id(a)] * shape[a][q], g += grad[a][q] * u[cell->node_id(a)];
            const Real k = std::abs(law(value, g.norm_sq()).k);
            for (unsigned int a = 0; a < n; ++a)
              {
                one[cell->node_id(a)] += weight[q] * shape[a][q];
                for (unsigned int b = 0; b < n; ++b)
                  terms[cell->node_id(a)] += weight[q] * k * std::abs((grad[a][q] * grad[b][q]) * u[cell->node_id(b)]);
              }
          }
      }
    const auto size = [](const std::vector<Real> & v) { return std::sqrt(std::inner_product(v.begin(), v.end(), v.begin(), Real(0))); };
    return 1e-12 * size(one) + std::numeric_limits<Real>::epsilon() * size(terms);
  }

private:
  const libMesh::MeshBase & mesh;
  const libMesh::NonlinearImplicitSystem & system;
  const std::function<Law(Real, Real)> & law;
  const std::vector<char> on_wall;
  const libMesh::FEType type;
  std::unique_ptr<libMesh::FEBase> fe;
  libMesh::QGauss points;
  std::unique_ptr<Sides> sides;
};

} // namespace

Solved solve_nonlinear(libMesh::MeshBase & mesh, const std::function<Law(Real, Real)> & law, const std::vector<Real> & start, const std::vector<libMesh::boundary_id_type> & wall,
                       const std::vector<libMesh::boundary_id_type> & outer, const std::vector<Point> & direction, Solver how, int most)
{
  if (mesh.n_processors() != 1)
    throw std::runtime_error("the field is solved on one rank");
  if (!mesh.is_prepared())
    throw std::invalid_argument("the mesh to solve on is not prepared for use");
  if (start.size() != mesh.max_node_id())
    throw std::invalid_argument("the first guess and the mesh do not match");
  if (outer.empty() != direction.empty())
    throw std::invalid_argument("outer sides and a direction go together");
  const libMesh::Elem * first = nullptr;
  for (const auto * cell : mesh.element_ptr_range())
    if (first = first ? first : cell; cell->type() != first->type())
      throw std::invalid_argument("the mesh to solve on has cells of more than one type");
    else if (!(scaled_jacobian(*cell) > 0))
      throw std::invalid_argument("cell " + std::to_string(cell->id()) + " is flat or turned over");
  std::vector<char> on_wall(mesh.max_node_id(), 0);
  for (const auto & side : wall_sides(mesh, wall))
    for (unsigned int k = 0; k < side.number; ++k)
      on_wall[side.nodes[k]] = 1;

  libMesh::EquationSystems systems(mesh);
  auto & system = systems.add_system<libMesh::NonlinearImplicitSystem>("field");
  system.add_variable("u", first->default_order() == libMesh::SECOND ? libMesh::SECOND : libMesh::FIRST, libMesh::LAGRANGE);
  systems.init();
  Equation equation(mesh, system, law, on_wall, outer, direction);
  for (const auto * node : mesh.node_ptr_range())
    system.solution->set(equation.dof(*node), on_wall[node->id()] ? 0 : start[node->id()]);
  system.solution->close();
  system.update();

  const Real nothing = equation.nothing(start);
  Solved solved;
  equation.residual_and_jacobian(*system.current_local_solution, system.rhs, nullptr, system);
  if (system.rhs->l2_norm() < nothing) // the guess is the answer. Not left to PETSc: hypre can not take down a multigrid with a smoother that was never set up
    {
      solved.field.resize(mesh.max_node_id());
      for (const auto * node : mesh.node_ptr_range())
        solved.field[node->id()] = on_wall[node->id()] ? 0 : start[node->id()];
      return solved;
    }

  auto & solver = dynamic_cast<libMesh::PetscNonlinearSolver<libMesh::Number> &>(*system.nonlinear_solver);
  solver.residual_and_jacobian_object = &equation;
  solver.use_default_monitor(false);
  solver.init("nonlinear_"); // its matrix is not symmetric: options meant for the other solves must not reach it
  auto & parameters = systems.parameters;
  parameters.set<unsigned int>("nonlinear solver maximum iterations") = most;
  parameters.set<unsigned int>("nonlinear solver maximum function evaluations") = 100 * most;
  parameters.set<Real>("nonlinear solver absolute residual tolerance") = nothing;
  parameters.set<Real>("nonlinear solver relative residual tolerance") = 1e-50; // the size of the first miss says how good the guess was, and nothing else
  parameters.set<Real>("nonlinear solver relative step tolerance") = 0;
  parameters.set<Real>("nonlinear solver absolute step tolerance") = 0;
  parameters.set<Real>("linear solver tolerance") = how == Solver::multigrid ? 1e-6 : 1e-10; // of each step's miss: the steps close the rest
  parameters.set<unsigned int>("linear solver maximum iterations") = 200;
  using libMesh::libmesh_ignore; // LibmeshPetscCall2 needs it
  KSP linear;
  PC pc;
  LibmeshPetscCall2(solver.comm(), SNESGetKSP(solver.snes(), &linear));
  LibmeshPetscCall2(solver.comm(), KSPGetPC(linear, &pc));
  if (how == Solver::multigrid)
    LibmeshPetscCall2(solver.comm(), KSPSetType(linear, KSPGMRES));
  if (libMesh::on_command_line("-nonlinear_pc_type"))
    ; // PETSc takes it from there when it solves; changing from a multigrid that was never set up brings hypre down, as above
  else if (how == Solver::multigrid)
    {
      LibmeshPetscCall2(solver.comm(), PCSetType(pc, PCHYPRE));
      LibmeshPetscCall2(solver.comm(), PCHYPRESetType(pc, "boomeramg"));
      set_up_multigrid(solver.comm(), pc, "nonlinear_", true);
    }
  else
    LibmeshPetscCall2(solver.comm(), PCSetType(pc, PCLU));
#ifdef PETSC_HAVE_SUITESPARSE
  if (how == Solver::direct && !libMesh::on_command_line("-nonlinear_pc_type"))
    LibmeshPetscCall2(solver.comm(), PCFactorSetMatSolverType(pc, MATSOLVERUMFPACK));
#endif
  system.solve();
  const int why = solver.get_converged_reason();
  solved.steps = system.n_nonlinear_iterations();
  if (why <= 0)
    throw std::runtime_error("Newton's method did not converge: PETSc's reason " + std::to_string(why) + " after " + std::to_string(solved.steps) + " steps");
  solved.field.resize(mesh.max_node_id());
  for (const auto * node : mesh.node_ptr_range())
    solved.field[node->id()] = (*system.solution)(equation.dof(*node));
  return solved;
}

Solved solve_eikonal(libMesh::MeshBase & mesh, const Reach & reach, const FromWall & exact, const std::vector<libMesh::boundary_id_type> & wall,
                     const std::vector<libMesh::boundary_id_type> & outer, const std::vector<Real> & start, Solver how)
{
  if (!(reach.floor > 0 && reach.growth >= 0 && std::isfinite(reach.floor + reach.growth)))
    throw std::invalid_argument("the smoothing's length must be over 0, and its growth 0 or more");
  // e lap(d) = div(e grad d) - grad e . grad d, and grad e is e' grad d. So -div(e grad d) + (1 + e') |grad d|^2 - 1 = 0
  const auto law = [reach](Real d, Real s) {
    const Real grown = reach.growth * d;
    Law l;
    l.k = std::hypot(reach.floor, grown), l.k_u = reach.growth * grown / l.k;
    l.b_s = 1 + l.k_u, l.b = l.b_s * s - 1, l.b_u = s * std::pow(reach.growth * reach.floor / l.k, 2) / l.k;
    return l;
  };
  return solve_nonlinear(mesh, law, start.empty() ? exact.distance : start, wall, outer, outer.empty() ? std::vector<Point>() : exact.direction, how);
}

Solved solve_p_form(libMesh::MeshBase & mesh, Real p, const std::vector<libMesh::boundary_id_type> & wall, const std::vector<Real> & start, Real soft, Solver how)
{
  if (!(p >= 2 && std::isfinite(p) && soft >= 0))
    throw std::invalid_argument("p must be 2 or more, and the softening 0 or more");
  if (start.size() != mesh.max_node_id())
    throw std::invalid_argument("the first guess and the mesh do not match");
  // c phi has the energy c^p A / p - c B, A the integral of |grad phi|^p and B that of phi: least at c^(p-1) = B / A
  const auto * first = *mesh.elements_begin();
  const libMesh::FEType type(first->default_order(), libMesh::LAGRANGE);
  auto fe = libMesh::FEBase::build(mesh.mesh_dimension(), type);
  libMesh::QGauss points(mesh.mesh_dimension(), type.default_quadrature_order());
  fe->attach_quadrature_rule(&points);
  const auto & weight = fe->get_JxW();
  const auto & shape = fe->get_phi();
  const auto & grad = fe->get_dphi();
  Real A = 0, B = 0, steepest = 0;
  for (const auto * cell : mesh.active_local_element_ptr_range())
    {
      fe->reinit(cell);
      for (unsigned int q = 0; q < points.n_points(); ++q)
        {
          Real value = 0;
          RealGradient g;
          for (unsigned int a = 0; a < cell->n_nodes(); ++a)
            value += start[cell->node_id(a)] * shape[a][q], g += grad[a][q] * start[cell->node_id(a)];
          A += weight[q] * std::pow(g.norm(), p), B += weight[q] * value, steepest = std::max(steepest, g.norm());
        }
    }
  if (!(A > 0 && B > 0))
    throw std::invalid_argument("the first guess of the p form is nothing, or not over 0");
  const Real c = std::pow(B / A, 1 / (p - 1)), least = std::pow(soft * c * steepest, 2);
  auto guess = start;
  for (auto & x : guess)
    x *= c;
  const auto law = [p, least](Real, Real s) {
    Law l;
    l.k = std::pow(s + least, (p - 2) / 2), l.k_s = p > 2 ? (p - 2) / 2 * std::pow(s + least, (p - 4) / 2) : 0, l.b = -1;
    return l;
  };
  return solve_nonlinear(mesh, law, guess, wall, {}, {}, how);
}

FromWall p_form_distance(const std::vector<Real> & phi, const std::vector<RealGradient> & gradient, Real p)
{
  if (phi.size() != gradient.size())
    throw std::invalid_argument("the field and its gradient do not match");
  FromWall from{std::vector<Real>(phi.size()), std::vector<Point>(phi.size())};
  for (std::size_t n = 0; n < phi.size(); ++n)
    {
      const Real g = gradient[n].norm();
      from.distance[n] = std::pow(std::pow(g, p) + p / (p - 1) * std::max(phi[n], Real(0)), (p - 1) / p) - std::pow(g, p - 1);
      if (g > 0)
        from.direction[n] = Point(gradient[n] / g);
    }
  return from;
}

} // namespace meshgen
