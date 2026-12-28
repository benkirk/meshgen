// The fault check. Sound meshes have none, their smallest scaled Jacobian is the one geometry gives, and their boundary
// has the sides it must. Each kind of fault, planted, is reported as that kind, where it is, and nothing else is.

#include "check.h"
#include "faults.h"
#include "shapes.h"

#include "libmesh/boundary_info.h"
#include "libmesh/elem.h"
#include "libmesh/mesh_generation.h"
#include "libmesh/node.h"

#include <algorithm>
#include <cmath>

using namespace libMesh;
using meshgen::Fault;
using meshgen::FaultKind;

namespace
{

constexpr unsigned int columns = 6;
const meshgen::Layers layers{1, 2, 5, 0};
constexpr Real pi = 3.14159265358979323846;

/// The cells whose fault of this kind is reported, sorted; for a side's fault, the first cell of it.
std::vector<dof_id_type> cells_of(const meshgen::MeshReport & r, FaultKind kind)
{
  std::vector<dof_id_type> out;
  for (const auto & f : r.faults)
    if (f.kind == kind)
      out.push_back(f.cells.at(0));
  std::sort(out.begin(), out.end());
  return out;
}

/// Whether the mesh has this one fault and no other, on this cell.
bool only(const MeshBase & mesh, FaultKind kind, dof_id_type cell)
{
  const auto r = meshgen::look_over(mesh);
  return r.faults.size() == 1 && r.count(kind) == 1 && cells_of(r, kind) == std::vector{cell};
}

/// Whether it is this one fault on this side of this cell.
bool only(const MeshBase & mesh, FaultKind kind, dof_id_type cell, unsigned int side)
{
  if (!only(mesh, kind, cell))
    return false;
  const auto r = meshgen::look_over(mesh);
  return r.faults[0].side == side;
}

// ------------------------------------------------------------------------------------------------------------ sound ones
void sound(const Parallel::Communicator & comm)
{
  for (const auto type : cell_types)
    for (const Real first : {0., 1e-2, 1e-5}) // 1e-5 under an arc of 0.1: wall cells of aspect ratio 10,000
      {
        ReplicatedMesh m(comm);
        const unsigned int n = 16, nl = 24;
        build(m, type, {1, 2, nl, first}, n);
        const auto r = meshgen::look_over(m);
        CHECK(r.faults.empty());
        CHECK(r.boundary_sides == (type == HEX8 ? 2 * n * n + 4 * n * nl : 2 * n + 2 * nl));
        const Real h = pi / 4 / n; // half the angle of a column
        if (first == 1e-5)
          {
            const auto * e = m.elem_ptr(0);
            CHECK((e->point(1) - e->point(0)).norm() / (e->point(type == HEX8 ? 4 : 3) - e->point(0)).norm() > 5e3);
          }
        // a chord leans on the radius by half the column's angle
        if (type == QUAD4)
          CHECK(std::abs(r.smallest_scaled_jacobian - std::cos(h)) < 1e-9);
        // a parabola through the arc's ends and middle leans at its end by what its three points give
        if (type == QUAD9)
          {
            const Real along = -1.5 * std::sin(0.) + 2 * std::sin(h) - 0.5 * std::sin(2 * h);
            const Real down = -1.5 + 2 * std::cos(h) - 0.5 * std::cos(2 * h);
            CHECK(std::abs(r.smallest_scaled_jacobian - along / std::hypot(along, down)) < 1e-9);
          }
      }
}

// The wall cells' aspect ratio at the bar's 10,000, measured, for every type
void sound_at_the_bar(const Parallel::Communicator & comm)
{
  for (const auto type : cell_types)
    {
      ReplicatedMesh m(comm);
      build(m, type, {1, 2, 40, 2e-6}, 16);
      const auto * e = m.elem_ptr(0);
      CHECK((e->point(1) - e->point(0)).norm() / (e->point(type == HEX8 ? 4 : 3) - e->point(0)).norm() > 1e4);
      CHECK(meshgen::look_over(m).faults.empty());
    }
}

// The scaled Jacobian of one cell of known shape: a parallelogram's is the sine of its angle; a box sheared by (a, b)
// has 1 / sqrt(1 + a^2 + b^2). Its size and aspect ratio do not matter.
void known_cells(const Parallel::Communicator & comm)
{
  for (const Real height : {1., 1e-6})
    for (const Real angle : {90., 60., 5.})
      for (const auto type : {QUAD4, QUAD9})
        {
          ReplicatedMesh m(comm);
          MeshTools::Generation::build_square(m, 1, 1, 0, 1, 0, 1, type);
          const Real t = angle * pi / 180;
          for (auto * n : m.node_ptr_range())
            *n = Point((*n)(0) + height * (*n)(1) * std::cos(t), height * (*n)(1) * std::sin(t));
          CHECK(std::abs(meshgen::scaled_jacobian(m.elem_ref(0)) - std::sin(t)) < 1e-9);
        }
  ReplicatedMesh m(comm);
  MeshTools::Generation::build_cube(m, 1, 1, 1, 0, 1, 0, 1, 0, 1, HEX8);
  for (auto * n : m.node_ptr_range())
    *n = Point((*n)(0) + 2 * (*n)(2), (*n)(1) - 3 * (*n)(2), (*n)(2));
  CHECK(std::abs(meshgen::scaled_jacobian(m.elem_ref(0)) - 1 / std::sqrt(14.)) < 1e-14);
}

// ------------------------------------------------------------------------------------------------------- the cells' faults
/// Cell 0 has node 0 on the mesh's corner, so moving that node moves no other cell. Put it `t` of the way to where the
/// corner is flat.
void push_corner(MeshBase & m, Real t)
{
  auto & e = *m.elem_ptr(0);
  Point flat_at;
  if (e.type() == QUAD4)
    flat_at = (e.point(1) + e.point(3)) / 2; // on the diagonal
  else if (e.type() == HEX8)
    flat_at = (e.point(1) + e.point(3) + e.point(4)) / 3; // in the plane of its three neighbours
  else
    flat_at = (4 * e.point(4) - e.point(1)) / 3; // where the parabola along side 0 starts with no speed
  *e.node_ptr(0) = Point(e.point(0) + t * (flat_at - e.point(0)));
}

void bad_cells(const Parallel::Communicator & comm)
{
  for (const auto type : cell_types)
    {
      ReplicatedMesh less(comm), flat(comm), over(comm);
      for (auto * m : {&less, &flat, &over})
        build(*m, type, layers, columns);
      push_corner(less, 0.9);
      push_corner(flat, 1);
      push_corner(over, 1.5);
      CHECK(meshgen::look_over(less).faults.empty());
      CHECK(only(flat, FaultKind::flat_cell, 0));
      CHECK(only(over, FaultKind::inverted_cell, 0));
      CHECK(meshgen::look_over(over).smallest_at == 0);
      CHECK(meshgen::look_over(over).smallest_scaled_jacobian < 0);
    }
}

// Every point of a cell is looked at. On a unit cell one node is moved, each in turn, so that the Jacobian is wrong at one
// point only, and what it is there follows by hand.
void every_point(const Parallel::Communicator & comm)
{
  const auto cell = [&](ReplicatedMesh & m, ElemType type) -> Elem & {
    if (type == HEX8)
      MeshTools::Generation::build_cube(m, 1, 1, 1, 0, 1, 0, 1, 0, 1, type);
    else
      MeshTools::Generation::build_square(m, 1, 1, 0, 1, 0, 1, type);
    return *m.elem_ptr(0);
  };
  const auto near = [](Real a, Real b) { return std::abs(a - b) < 1e-12; };

  // First-order cells: a corner moved by t / dim along each axis into the cell is flat at t = 1. Its edges are then the
  // unit vectors less that move, whose determinant is 1 - t.
  for (const auto type : {QUAD4, HEX8})
    for (const Real t : {0.9, 1.2})
      for (unsigned int c = 0; c < (type == HEX8 ? 8u : 4u); ++c)
        {
          ReplicatedMesh m(comm);
          auto & e = cell(m, type);
          const unsigned int dim = e.dim();
          for (unsigned int k = 0; k < dim; ++k)
            (*e.node_ptr(c))(k) += (e.point(c)(k) < 0.5 ? t : -t) / dim;
          const Real edge = std::sqrt(std::pow(1 - t / dim, 2) + (dim - 1) * std::pow(t / dim, 2));
          CHECK(near(meshgen::scaled_jacobian(e), (1 - t) / std::pow(edge, dim)));
        }

  // QUAD9, side c from corner c to corner c + 1. A corner moved by a along its side: the tangent along the side there is
  // (1 - 3a) / 2, the one across it (-3a, 1) / 2.
  for (unsigned int c = 0; c < 4; ++c)
    {
      for (const Real a : {0.2, 0.5})
        {
          ReplicatedMesh m(comm);
          auto & e = cell(m, QUAD9);
          *e.node_ptr(c) = Point(e.point(c) + a * (e.point((c + 1) % 4) - e.point(c)));
          CHECK(near(meshgen::scaled_jacobian(e), (a < 1. / 3 ? 1 : -1) / std::hypot(3 * a, 1)));
        }
      // The centre moved by 0.3 towards the middle of side c: only there does the tangent across, (1 - 4 * 0.3) / 2, turn
      // back, and it stays square to the side.
      ReplicatedMesh m(comm);
      auto & e = cell(m, QUAD9);
      *e.node_ptr(8) = Point(e.point(8) + 0.6 * (e.point(4 + c) - e.point(8)));
      CHECK(near(meshgen::scaled_jacobian(e), -1));
    }

  // The four middle nodes slid by d along their sides, opposite ones opposite ways: the centre's tangents (1/2, d) and
  // (d, 1/2) lean towards each other, and no other node's do by as much.
  const Real d = 0.2;
  ReplicatedMesh m(comm);
  auto & e = cell(m, QUAD9);
  (*e.node_ptr(4))(0) -= d;
  (*e.node_ptr(5))(1) += d;
  (*e.node_ptr(6))(0) += d;
  (*e.node_ptr(7))(1) -= d;
  CHECK(near(meshgen::scaled_jacobian(e), (0.25 - d * d) / (0.25 + d * d)));
}

// Seen in a mirror every cell is turned over, and nothing else changes.
void mirrored(const Parallel::Communicator & comm)
{
  for (const auto type : cell_types)
    {
      ReplicatedMesh m(comm);
      build(m, type, layers, columns);
      const Real before = meshgen::look_over(m).smallest_scaled_jacobian;
      for (auto * n : m.node_ptr_range())
        (*n)(1) = -(*n)(1);
      const auto r = meshgen::look_over(m);
      CHECK(r.count(FaultKind::inverted_cell) == m.n_elem());
      CHECK(r.faults.size() == m.n_elem());
      CHECK(r.smallest_scaled_jacobian <= -before);
    }
}

// ------------------------------------------------------------------------------------------------------- the sides' faults
void bad_sides(const Parallel::Communicator & comm)
{
  for (const auto type : cell_types)
    {
      const unsigned int up = type == HEX8 ? 5 : 2; // the outward side
      ReplicatedMesh none(comm), two(comm), inside(comm);
      for (auto * m : {&none, &two, &inside})
        build(*m, type, layers, columns);
      none.get_boundary_info().remove_side(none.elem_ptr(2), 0);
      CHECK(only(none, FaultKind::boundary_side_no_set, 2, 0));
      two.get_boundary_info().add_side(two.elem_ptr(3), 0, 99);
      CHECK(only(two, FaultKind::boundary_side_many_sets, 3, 0));
      // the side between a wall cell and the one above it, named from either cell, is one fault
      const dof_id_type above = 1 + (type == HEX8 ? columns * columns : columns);
      inside.get_boundary_info().add_side(inside.elem_ptr(1), up, 99);
      CHECK(only(inside, FaultKind::interior_side_in_set, 1, up));
      inside.get_boundary_info().add_side(inside.elem_ptr(above), 0, 99);
      CHECK(only(inside, FaultKind::interior_side_in_set, 1, up));
      CHECK((meshgen::look_over(inside).faults[0].cells == std::vector<dof_id_type>{1, above}));
    }
}

// A third cell on an inner side. It is a copy of the cell above that side, its other nodes its own and moved out of the
// way of the old ones, its other sides in a set, so that the shared side is all that is wrong.
void three_cells_on_a_side(const Parallel::Communicator & comm)
{
  for (const auto type : cell_types)
    {
      ReplicatedMesh m(comm);
      build(m, type, layers, columns);
      const dof_id_type above = 1 + (type == HEX8 ? columns * columns : columns);
      const auto & old = m.elem_ref(above);
      auto * e = m.add_elem(Elem::build_with_id(type, m.max_elem_id()));
      const auto shared = old.nodes_on_side(0);
      for (unsigned int n = 0; n < old.n_nodes(); ++n)
        if (std::count(shared.begin(), shared.end(), n))
          e->set_node(n, m.node_ptr(old.node_id(n)));
        else
          e->set_node(n, m.add_point(old.point(n) * 1.01, m.max_node_id()));
      for (unsigned int s = 1; s < e->n_sides(); ++s)
        m.get_boundary_info().add_side(e, s, 50);
      CHECK(only(m, FaultKind::crowded_side, 1, type == HEX8 ? 5 : 2));
      CHECK(meshgen::look_over(m).faults[0].cells.size() == 3);
    }
}

// ------------------------------------------------------------------------------------------------------- the nodes' faults
void bad_nodes(const Parallel::Communicator & comm)
{
  for (const auto type : cell_types)
    {
      ReplicatedMesh unused(comm), torn(comm);
      for (auto * m : {&unused, &torn})
        build(*m, type, layers, columns);
      const auto extra = unused.max_node_id();
      unused.add_point(Point(0.1, 0.2, type == HEX8 ? 0.3 : 0), extra);
      auto r = meshgen::look_over(unused);
      CHECK(r.faults.size() == 1 && r.faults[0].kind == FaultKind::unused_node);
      CHECK(r.faults[0].nodes == std::vector{extra});

      // Tear one cell from the mesh at one node: the node is doubled, and the cell's inner sides at it come apart, both
      // lips of each now on the boundary and in no set. The cell is the one with node 0 on the wall and i = 1: its sides
      // at that node are the wall's, which keeps its set, and those towards the cells beside it.
      auto * e = torn.elem_ptr(1);
      const auto old = e->node_id(0), copy = torn.max_node_id();
      unsigned int inner = 0;
      for (unsigned int s = 0; s < e->n_sides(); ++s)
        {
          const auto on = e->nodes_on_side(s);
          std::vector<boundary_id_type> ids;
          torn.get_boundary_info().boundary_ids(e, s, ids);
          inner += ids.empty() && std::count(on.begin(), on.end(), 0u);
        }
      e->set_node(0, torn.add_point(torn.point(old), copy));
      r = meshgen::look_over(torn);
      CHECK(r.count(FaultKind::coincident_nodes) == 1);
      CHECK(inner == 1);
      CHECK(r.count(FaultKind::boundary_side_no_set) == 2 * inner);
      CHECK(r.faults.size() == 1 + 2 * inner);
      for (const auto & f : r.faults)
        if (f.kind == FaultKind::coincident_nodes)
          CHECK((f.nodes == std::vector{old, copy}));
    }
}

// Close is not the same place: thin wall cells are not faults, however thin, and a gap of round-off is one, however far
// from the origin the mesh lies.
void how_close(const Parallel::Communicator & comm)
{
  for (const Real first : {1e-6, 1e-9})
    {
      ReplicatedMesh m(comm);
      build(m, QUAD4, {1, 2, 60, first}, 16);
      CHECK(meshgen::look_over(m).count(FaultKind::coincident_nodes) == 0);
    }
  for (const Real far : {0., 1e3})
    {
      ReplicatedMesh m(comm);
      build(m, QUAD4, layers, columns);
      m.add_point(m.point(20) + Point(1e-13, 1e-13), m.max_node_id());
      for (auto * n : m.node_ptr_range())
        (*n)(0) += far;
      CHECK(meshgen::look_over(m).count(FaultKind::coincident_nodes) == 1);
    }
}

// An edge gone to round-off: its ends are at one place, although the shortest edge at either is no longer than the gap.
void collapsed_edge(const Parallel::Communicator & comm)
{
  for (const auto type : cell_types)
    {
      ReplicatedMesh m(comm);
      build(m, type, layers, columns);
      auto & e = *m.elem_ptr(0);
      const unsigned int up = type == HEX8 ? 4 : 3; // the node above node 0
      *e.node_ptr(up) = Point(e.point(0) + Point(4e-16, 4e-16));
      const auto r = meshgen::look_over(m);
      CHECK(r.count(FaultKind::coincident_nodes) == 1);
      CHECK(r.count(FaultKind::flat_cell) + r.count(FaultKind::inverted_cell) >= 1);
    }
}

void refusals(const Parallel::Communicator & comm)
{
  ReplicatedMesh none(comm), triangles(comm), bent(comm), nan(comm);
  MeshTools::Generation::build_square(triangles, 2, 2, 0, 1, 0, 1, TRI3);
  build(bent, QUAD4, layers, columns);
  bent.node_ref(3)(2) = 1e-3;
  build(nan, QUAD4, layers, columns);
  nan.node_ref(3)(0) = std::nan("");
  CHECK(refuses([&] { meshgen::look_over(none); }, "no cells"));
  CHECK(refuses([&] { meshgen::look_over(triangles); }, "TRI3"));
  CHECK(refuses([&] { meshgen::look_over(bent); }, "node 3 of a 2D mesh is off z = 0"));
  CHECK(refuses([&] { meshgen::look_over(nan); }, "node 3 has a coordinate that is not a number"));
}

} // namespace

int main(int argc, char ** argv)
{
  return run_tests(argc, argv,
                   {{"sound meshes have no fault, and the Jacobian geometry gives", sound},
                    {"wall cells of aspect ratio 10,000", sound_at_the_bar},
                    {"one cell of known shape", known_cells},
                    {"a flat cell and one turned over", bad_cells},
                    {"every point of a cell", every_point},
                    {"a mirrored mesh", mirrored},
                    {"sides in no set, in two, and inner ones in one", bad_sides},
                    {"three cells on a side", three_cells_on_a_side},
                    {"a doubled node and an unused one", bad_nodes},
                    {"how close is one place", how_close},
                    {"an edge gone to round-off", collapsed_edge},
                    {"what is not looked at", refusals}});
}
