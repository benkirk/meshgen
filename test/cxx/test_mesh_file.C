// The reader and the writer: what is written is read back exactly, and the file itself holds what the Exodus II layout
// says it must, worked out by hand.

#include "check.h"
#include "compare.h"
#include "mesh_file.h"
#include "shapes.h"

#include "libmesh/boundary_info.h"
#include "libmesh/elem.h"
#include "libmesh/exodusII_io.h"
#include "libmesh/exodusII_io_helper.h"
#include "libmesh/mesh_generation.h"
#include "libmesh/node.h"

#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <sstream>

using namespace libMesh;

namespace
{

using Sets = std::set<std::tuple<dof_id_type, unsigned short, boundary_id_type>>;

Sets side_list(const MeshBase & mesh)
{
  const auto l = mesh.get_boundary_info().build_side_list();
  return {l.begin(), l.end()};
}

/// Everything the format carries: nodes by their bits, cells, blocks, side sets, names.
void check_same(const MeshBase & a, const MeshBase & b)
{
  CHECK(a.n_nodes() == b.n_nodes());
  CHECK(a.n_elem() == b.n_elem());
  CHECK(a.mesh_dimension() == b.mesh_dimension());
  std::size_t nodes_off = 0, cells_off = 0;
  for (const auto * n : a.node_ptr_range())
    {
      const auto * m = b.query_node_ptr(n->id());
      for (unsigned int k = 0; k < 3; ++k)
        nodes_off += !m || std::bit_cast<std::uint64_t>((*n)(k)) != std::bit_cast<std::uint64_t>((*m)(k));
    }
  for (const auto * e : a.element_ptr_range())
    {
      const auto * f = b.query_elem_ptr(e->id());
      if (!f || e->type() != f->type() || e->subdomain_id() != f->subdomain_id())
        {
          ++cells_off;
          continue;
        }
      for (unsigned int n = 0; n < e->n_nodes(); ++n)
        cells_off += e->node_id(n) != f->node_id(n);
    }
  CHECK(nodes_off == 0);
  CHECK(cells_off == 0);
  CHECK(!side_list(a).empty());
  CHECK(side_list(a) == side_list(b));
  CHECK(a.get_boundary_info().get_sideset_name_map() == b.get_boundary_info().get_sideset_name_map());
  CHECK(a.get_subdomain_name_map() == b.get_subdomain_name_map());
}

void round_trip(const Parallel::Communicator & comm)
{
  for (const auto type : cell_types)
    {
      ReplicatedMesh a(comm), b(comm);
      build(a, type, {1, 2, 9, 1e-5}, 7);
      // two blocks whose cells alternate, with ids that are not 0 and 1
      for (auto * e : a.element_ptr_range())
        e->subdomain_id() = e->id() % 2 ? 7 : 3;
      a.subdomain_name(3) = "even";
      a.subdomain_name(7) = "odd";
      a.get_boundary_info().sideset_name(meshgen::wall_side) = "the wall, renamed";
      meshgen::write_mesh(a, "round_trip.e");
      meshgen::read_mesh(b, "round_trip.e");
      check_same(a, b);
    }
}

// A file with faults has to come back with them, or the fault check would look at another mesh.
void faults_survive(const Parallel::Communicator & comm)
{
  for (const auto type : cell_types)
    {
      ReplicatedMesh a(comm), b(comm);
      build(a, type, {1, 2, 4, 0}, 4);
      Node * n0 = a.elem_ptr(0)->node_ptr(0), * n1 = a.elem_ptr(0)->node_ptr(1);
      a.elem_ptr(0)->set_node(0, n1);
      a.elem_ptr(0)->set_node(1, n0);
      a.add_point(Point(5, 5, type == HEX8 ? 5 : 0), a.max_node_id());
      a.get_boundary_info().add_side(a.elem_ptr(0), 0, 77);
      a.get_boundary_info().add_side(a.elem_ptr(1), type == HEX8 ? 5 : 2, 78);
      meshgen::write_mesh(a, "faults.exo");
      meshgen::read_mesh(b, "faults.exo");
      check_same(a, b);
    }
}

// Fields go through the file bit for bit, by the nodes' numbers, and the mesh beside them is what it was.
void nodal_fields(const Parallel::Communicator & comm)
{
  using Limits = std::numeric_limits<Real>;
  for (const auto type : cell_types)
    for (const unsigned int gap : {0u, 3u}) // a node of no cell too, next in number or some way on
      {
        ReplicatedMesh a(comm), b(comm), plain(comm);
        a.allow_renumbering(false);
        build(a, type, {1, 2, 9, 1e-5}, 7);
        a.add_point(Point(5, 5, type == HEX8 ? 5 : 0), a.max_node_id() + gap);
        std::vector<meshgen::NodalField> fields{{"wall_distance", {}}, {"x", {}}, {std::string(32, 'n'), {}}};
        for (auto & f : fields)
          f.values.resize(a.max_node_id());
        for (const auto * n : a.node_ptr_range())
          {
            fields[0].values[n->id()] = std::sin(1. + n->id()) * std::pow(10., int(n->id() % 60) - 30);
            fields[1].values[n->id()] = (*n)(0);
            fields[2].values[n->id()] = -1. / (1 + n->id());
          }
        const Real odd[] = {-0., Limits::denorm_min(), Limits::max(), Limits::infinity(), Limits::quiet_NaN()};
        std::copy(std::begin(odd), std::end(odd), fields[0].values.begin());

        meshgen::write_mesh(a, "fields.e", fields);
        std::vector<meshgen::NodalField> back{{"left over", {}}};
        meshgen::read_mesh(b, "fields.e", &back);
        check_same(a, b);
        meshgen::read_mesh(plain, "fields.e");
        check_same(a, plain);
        CHECK(back.size() == fields.size());
        for (std::size_t f = 0; f < std::min(back.size(), fields.size()); ++f)
          {
            CHECK(back[f].name == fields[f].name);
            CHECK(back[f].values.size() == fields[f].values.size());
            std::size_t off = 0;
            for (const auto * n : a.node_ptr_range())
              off += std::bit_cast<std::uint64_t>(back[f].values.at(n->id())) != std::bit_cast<std::uint64_t>(fields[f].values[n->id()]);
            CHECK(off == 0);
          }
        // preparing the mesh deletes the node of no cell, and the others keep their numbers
        b.prepare_for_use();
        CHECK(b.n_nodes() + 1 == a.n_nodes());
        std::size_t off = 0;
        for (const auto * n : b.node_ptr_range())
          off += back.at(1).values.at(n->id()) != (*n)(0);
        CHECK(off == 0);
      }
}

// A mesh that came from a file, and has not been prepared, is written again as it is: with fields and without, a node of no cell and all.
void written_again(const Parallel::Communicator & comm)
{
  for (const auto type : cell_types)
    for (const bool with : {false, true})
      {
        ReplicatedMesh a(comm), b(comm), c(comm);
        a.allow_renumbering(false);
        build(a, type, {1, 2, 9, 1e-5}, 7);
        a.add_point(Point(5, 5, type == HEX8 ? 5 : 0), a.max_node_id());
        meshgen::write_mesh(a, "once.e");
        meshgen::read_mesh(b, "once.e");
        CHECK(b.spatial_dimension() == (type == HEX8 ? 3 : 2));
        std::vector<meshgen::NodalField> fields, back;
        if (with)
          fields.push_back({"x", std::vector<Real>(b.max_node_id(), 0.1)});
        meshgen::write_mesh(b, "twice.e", fields);
        meshgen::read_mesh(c, "twice.e", &back);
        check_same(a, c);
        CHECK(back.size() == fields.size() && (!with || back[0].values == fields[0].values));
      }
}

// Of a file with several time steps, the last; of one with no fields, none.
void which_fields(const Parallel::Communicator & comm)
{
  ReplicatedMesh a(comm), b(comm), c(comm);
  build(a, QUAD4, {}, 4);
  const std::size_t n = a.max_node_id();
  {
    ExodusII_IO out(a);
    out.write_nodal_data("steps.e", std::vector<Number>(2 * n, 1), {"p", "q"});
    auto & helper = out.get_exio_helper();
    for (const int step : {2, 3})
      {
        for (const int field : {1, 2})
          helper.write_nodal_values(field, std::vector<Real>(n, 10 * step + field), step);
        helper.write_timestep(step, 0.5 * step);
      }
  }
  std::vector<meshgen::NodalField> fields;
  meshgen::read_mesh(b, "steps.e", &fields);
  CHECK(fields.size() == 2 && fields[0].name == "p" && fields[1].name == "q");
  CHECK(fields.at(0).values == std::vector<Real>(n, 31) && fields.at(1).values == std::vector<Real>(n, 32));
  meshgen::write_mesh(a, "none.e");
  meshgen::read_mesh(c, "none.e", &fields);
  CHECK(fields.empty());
}

// The comparison that the refactoring rests on: each thing changed by the least there is, written, read back, and found, and nothing else said.
void compared(const Parallel::Communicator & comm)
{
  using Change = std::function<void(MeshBase &)>;
  const std::vector<std::pair<const char *, Change>> changes{
      {"1 nodes differ, by at most ", [](MeshBase & m) { Real & x = m.node_ref(5)(0); x = std::nextafter(x, 10); }},
      {"1 nodes differ, by at most ", [](MeshBase & m) { Real & y = m.node_ref(5)(1); y = std::nextafter(y, 10); }},
      {"1 cells differ in type, block or nodes, the first of them cell 3", [](MeshBase & m) {
         Node * a = m.elem_ptr(3)->node_ptr(0), * b = m.elem_ptr(3)->node_ptr(1);
         m.elem_ptr(3)->set_node(0, b), m.elem_ptr(3)->set_node(1, a);
       }},
      {"the side sets' names differ", [](MeshBase & m) { m.get_boundary_info().sideset_name(meshgen::wall_side) = "another"; }},
      {"the blocks' names differ", [](MeshBase & m) { m.subdomain_name(0) = "another"; }}};
  for (const auto type : cell_types)
    {
      const auto said = [&](const Change & change) {
        ReplicatedMesh a(comm), b(comm), read_a(comm), read_b(comm);
        for (auto * m : {&a, &b})
          build(*m, type, {1, 2, 9, 1e-5}, 7);
        change(b);
        meshgen::write_mesh(a, "one.e"), meshgen::write_mesh(b, "other.e");
        meshgen::read_mesh(read_a, "one.e"), meshgen::read_mesh(read_b, "other.e");
        return meshgen::differences(read_a, read_b);
      };
      CHECK(said([](MeshBase &) {}).empty());
      for (const auto & [words, change] : changes)
        {
          const auto lines = said(change);
          CHECK(lines.size() == 1 && lines[0].rfind(words, 0) == 0);
        }
      const auto moved = said(changes[0].second);
      CHECK(!moved.empty() && moved[0].find(": node 5 at (") != std::string::npos);
      // a side moved to another set that is there already: it is missing from one and new in the other
      const auto sides = said([](MeshBase & m) {
        auto & sets = m.get_boundary_info();
        const auto [cell, side, set] = sets.build_side_list()[0];
        sets.remove_side(m.elem_ptr(cell), side, set);
        sets.add_side(m.elem_ptr(cell), side, set == meshgen::wall_side ? meshgen::outer_side : meshgen::wall_side);
      });
      CHECK(sides.size() == 2 && sides[0].rfind("1 sides are in a side set of the first mesh only", 0) == 0 &&
            sides[1].rfind("1 sides are in a side set of the second mesh only", 0) == 0);
      const auto more = said([](MeshBase & m) { m.add_point(Point(5, 5, 0), m.max_node_id()); });
      CHECK(more.size() == 1 && more[0].ends_with(" nodes"));
    }
}

void refusals(const Parallel::Communicator & comm)
{
  ReplicatedMesh triangles(comm), quads(comm), again(comm), none(comm), more(comm);
  MeshTools::Generation::build_square(triangles, 2, 2, 0, 1, 0, 1, TRI3);
  build(quads, QUAD4, {}, 4);
  CHECK(refuses([&] { meshgen::write_mesh(triangles, "t.e"); }, "is a TRI3, not a QUAD4, QUAD9 or HEX8"));
  CHECK(refuses([&] { meshgen::write_mesh(none, "n.e"); }, "a mesh of no cells"));
  CHECK(refuses([&] { meshgen::write_mesh(quads, "mesh.xda"); }, "ends in .e, .exo or .exd"));
  CHECK(refuses([&] { meshgen::read_mesh(again, "not-there.e"); }, "no such file"));
  meshgen::write_mesh(quads, "quads.exd");
  // netCDF-3 with 64-bit offsets, by the file's first four bytes: other machines' libMesh cannot open netCDF-4
  {
    std::ifstream file("quads.exd", std::ios::binary);
    std::array<char, 4> magic{};
    file.read(magic.data(), 4);
    CHECK((magic == std::array<char, 4>{'C', 'D', 'F', 2}));
  }
  CHECK(refuses([&] { meshgen::read_mesh(quads, "quads.exd"); }, "is not empty"));
  const std::vector<Real> right(quads.max_node_id()), wrong(quads.max_node_id() - 1);
  const auto write = [&](const std::vector<meshgen::NodalField> & fields) { meshgen::write_mesh(quads, "not-written.e", fields); };
  CHECK(refuses([&] { write({{"a", right}, {"b", wrong}}); }, "the nodal field b has 44 values for 45 nodes"));
  CHECK(refuses([&] { write({{"", right}}); }, "without a name"));
  CHECK(refuses([&] { write({{"a", right}, {"b", right}, {"a", right}}); }, "two nodal fields are named a"));
  CHECK(refuses([&] { write({{std::string(33, 'n'), right}}); }, "more than 32 letters"));
  CHECK(!std::ifstream("not-written.e"));
  // two fields of one name, in a file another tool wrote
  {
    ExodusII_IO(quads).write_nodal_data("twice.e", std::vector<Number>(2 * quads.max_node_id()), {"a", "a"});
    ReplicatedMesh twice(comm);
    std::vector<meshgen::NodalField> fields;
    CHECK(refuses([&] { meshgen::read_mesh(twice, "twice.e", &fields); }, "two nodal fields are named a"));
  }
  // a cell type the solver does not take, in a file another tool wrote
  triangles.write("triangles.e");
  CHECK(refuses([&] { meshgen::read_mesh(more, "triangles.e"); }, "is a TRI3"));
}

// ---------------------------------------------------------------------------------------- the file, seen by another tool
/// The variables of an Exodus file as ncdump prints them, blanks and line ends removed.
std::map<std::string, std::string> dump(const std::string & file)
{
  const std::string command = std::string(NCDUMP) + " -p 9,17 " + file;
  const std::unique_ptr<FILE, int (*)(FILE *)> pipe(popen(command.c_str(), "r"), pclose);
  if (!pipe)
    throw std::runtime_error("cannot run " + command);
  std::string text;
  std::array<char, 4096> part;
  while (const auto n = std::fread(part.data(), 1, part.size(), pipe.get()))
    text.append(part.data(), n);
  std::map<std::string, std::string> out;
  std::istringstream data(text.substr(std::min(text.size(), text.find("data:") + 5)));
  for (std::string entry; std::getline(data, entry, ';');)
    {
      std::erase_if(entry, [](unsigned char c) { return std::isspace(c); });
      if (const auto eq = entry.find('='); eq != std::string::npos)
        out[entry.substr(0, eq)] = entry.substr(eq + 1);
    }
  std::istringstream head(text);
  for (std::string line; std::getline(head, line);)
    if (const auto at = line.find(":elem_type = "); at != std::string::npos)
      out["elem_type"] = line.substr(at + 13, line.rfind(';') - at - 14);
  return out;
}

Elem * add(MeshBase & mesh, ElemType type, const std::vector<unsigned int> & nodes)
{
  auto * e = mesh.add_elem(Elem::build_with_id(type, mesh.n_elem()));
  for (unsigned int n = 0; n < nodes.size(); ++n)
    e->set_node(n, mesh.node_ptr(nodes[n]));
  return e;
}

// The numbers below are the format's, by hand: nodes, cells and sides count from 1. A quad's sides are its edges 1-2,
// 2-3, 3-4, 4-1. A hex's are 1-2-6-5, 2-3-7-6, 3-4-8-7, 1-5-8-4, 1-4-3-2 (below) and 5-6-7-8 (above).
void layout_quad4(const Parallel::Communicator & comm)
{
  // two cells side by side, x = 0, 1, 3 and y = 0, 2
  ReplicatedMesh m(comm, 2);
  m.allow_renumbering(false);
  for (unsigned int n = 0; n < 6; ++n)
    m.add_point(Point(std::array{0, 1, 3}[n % 3], n / 3 * 2), n);
  auto * a = add(m, QUAD4, {0, 1, 4, 3}), * b = add(m, QUAD4, {1, 2, 5, 4});
  auto & sets = m.get_boundary_info();
  sets.add_side(a, 0, 10), sets.add_side(b, 0, 10);
  sets.add_side(b, 1, 20);
  sets.add_side(a, 3, 30);
  sets.sideset_name(20) = "right";
  m.prepare_for_use();
  meshgen::write_mesh(m, "layout4.e", {{"p", {1, 2, 3, 4, 5, 6}}, {"minus_q", {0, -0.5, -1, -1.5, -2, -2.5}}});
  auto d = dump("layout4.e");
  CHECK(d["elem_type"] == "\"QUAD4\"" || d["elem_type"] == "\"QUAD\"");
  CHECK(d["coordx"] == "0,1,3,0,1,3");
  CHECK(d["coordy"] == "0,0,0,2,2,2");
  CHECK(d["connect1"] == "1,2,5,4,2,3,6,5");
  CHECK(d["ss_prop1"] == "10,20,30");
  CHECK(d["elem_ss1"] == "1,2" && d["side_ss1"] == "1,1");
  CHECK(d["elem_ss2"] == "2" && d["side_ss2"] == "2");
  CHECK(d["elem_ss3"] == "1" && d["side_ss3"] == "4");
  CHECK(d["ss_names"] == "\"\",\"right\",\"\"");
  CHECK(d["name_nod_var"] == "\"p\",\"minus_q\"");
  CHECK(d["vals_nod_var1"] == "1,2,3,4,5,6");
  CHECK(d["vals_nod_var2"] == "0,-0.5,-1,-1.5,-2,-2.5");
  CHECK(d["time_whole"] == "0");
}

void layout_quad9(const Parallel::Communicator & comm)
{
  // one cell, nodes numbered row by row: the corners, then the edges' middles in the order of the sides, then the centre
  ReplicatedMesh m(comm, 2);
  m.allow_renumbering(false);
  for (unsigned int n = 0; n < 9; ++n)
    m.add_point(Point(n % 3, 0.25 * (n / 3)), n);
  auto * a = add(m, QUAD9, {0, 2, 8, 6, 1, 5, 7, 3, 4});
  for (unsigned int s = 0; s < 4; ++s)
    m.get_boundary_info().add_side(a, s, 4 - s);
  m.prepare_for_use();
  meshgen::write_mesh(m, "layout9.e");
  auto d = dump("layout9.e");
  CHECK(d["elem_type"] == "\"QUAD9\"");
  CHECK(d["coordx"] == "0,1,2,0,1,2,0,1,2");
  CHECK(d["coordy"] == "0,0,0,0.25,0.25,0.25,0.5,0.5,0.5");
  CHECK(d["connect1"] == "1,3,9,7,2,6,8,4,5");
  CHECK(d["ss_prop1"] == "1,2,3,4");
  CHECK(d["side_ss1"] == "4" && d["side_ss2"] == "3" && d["side_ss3"] == "2" && d["side_ss4"] == "1");
}

void layout_hex8(const Parallel::Communicator & comm)
{
  // one box, 1 by 2 by 4; each side in a set whose id is 100 more than the number of its side in the format
  ReplicatedMesh m(comm, 3);
  m.allow_renumbering(false);
  const int x[] = {0, 1, 1, 0, 0, 1, 1, 0}, y[] = {0, 0, 2, 2, 0, 0, 2, 2}, z[] = {0, 0, 0, 0, 4, 4, 4, 4};
  for (unsigned int n = 0; n < 8; ++n)
    m.add_point(Point(x[n], y[n], z[n]), n);
  auto * a = add(m, HEX8, {0, 1, 2, 3, 4, 5, 6, 7});
  // by where each side is, not by libMesh's number for it: y = 0, x = 1, y = 2, x = 0, z = 0, z = 4
  const Point middle[] = {{0.5, 0, 2}, {1, 1, 2}, {0.5, 2, 2}, {0, 1, 2}, {0.5, 1, 0}, {0.5, 1, 4}};
  for (unsigned int s = 0; s < 6; ++s)
    for (unsigned int k = 0; k < 6; ++k)
      if ((a->side_ptr(s)->vertex_average() - middle[k]).norm() < 1e-12)
        m.get_boundary_info().add_side(a, s, 101 + k);
  m.prepare_for_use();
  meshgen::write_mesh(m, "layout8.e");
  auto d = dump("layout8.e");
  CHECK(d["elem_type"] == "\"HEX8\"" || d["elem_type"] == "\"HEX\"");
  CHECK(d["coordx"] == "0,1,1,0,0,1,1,0");
  CHECK(d["coordy"] == "0,0,2,2,0,0,2,2");
  CHECK(d["coordz"] == "0,0,0,0,4,4,4,4");
  CHECK(d["connect1"] == "1,2,3,4,5,6,7,8");
  CHECK(d["ss_prop1"] == "101,102,103,104,105,106");
  for (int k = 1; k <= 6; ++k)
    CHECK(d["side_ss" + std::to_string(k)] == std::to_string(k));
}

} // namespace

int main(int argc, char ** argv)
{
  return run_tests(argc, argv,
                   {{"what is written is read back exactly", round_trip},
                    {"a mesh with faults is read back with them", faults_survive},
                    {"nodal fields come back exactly", nodal_fields},
                    {"a mesh from a file is written again", written_again},
                    {"the last time step, or no fields", which_fields},
                    {"a change of one thing is found", compared},
                    {"what is not taken is refused by name", refusals},
                    {"the file's layout, QUAD4", layout_quad4},
                    {"the file's layout, QUAD9", layout_quad9},
                    {"the file's layout, HEX8", layout_hex8}});
}
