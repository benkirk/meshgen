// A case file: what its rows say is what the jobs are given, in the units and order they expect, and what it lacks is named.

#include "case.h"
#include "check.h"

#include <cmath>
#include <fstream>

using namespace meshgen;

namespace
{

Case written(const std::string & text)
{
  std::ofstream("test.case") << text;
  return Case("test.case");
}

bool near(double a, double b) { return std::abs(a - b) <= 1e-14 * std::max(1., std::abs(b)); }

void rows(const libMesh::Parallel::Communicator &)
{
  const auto c = written("# a comment\n\nfillet 0.1  # another\nfront 1 2\nlayers 110\nfront 3 4\nmargin 0 .1\nmargin 0.2\n");
  CHECK(c.one("fillet") == 0.1);
  CHECK(c.one("layers", 7) == 110 && c.one("cells", 7) == 7);
  CHECK(c.has("front") && !c.has("cells") && !c.has("#"));
  CHECK((c.all("front", 2) == std::vector<std::vector<double>>{{1, 2}, {3, 4}})); // in the file's order
  CHECK((c.points("front") == std::vector<Complex>{{1, 2}, {3, 4}}));
  CHECK(c.any("margin").size() == 2 && c.any("margin")[1].size() == 1);
  CHECK(refuses([&] { c.one("cells"); }, "the case file has no cells"));
  CHECK(refuses([&] { c.all("margin", 2); }, "the case file's margin takes 2 numbers"));
  CHECK(refuses([&] { Case("not-there.case"); }, "no case file not-there.case"));
}

void solver(const libMesh::Parallel::Communicator &)
{
  const auto c = written("stream 2 30\nsides 400 100 200 300\n");
  const auto sides = c.sides();
  CHECK(sides[0] == 400 && sides[1] == 100 && sides[2] == 200 && sides[3] == 300);
  const auto s = c.stream();
  CHECK(s.mach == 2 && near(s.mach_angle, 30)); // the sine of the Mach angle is 1/2
  CHECK(near(s.way.real(), std::sqrt(0.75)) && near(s.way.imag(), 0.5));
  const auto none = written("sides 1 2 3\nstream 7\n");
  CHECK(refuses([&] { none.sides(); }, "sides takes 4 numbers"));
  CHECK(refuses([&] { none.stream(); }, "stream takes 2 numbers"));
}

void wall(const libMesh::Parallel::Communicator &)
{
  // micrometres by the distance from a nose that is 50 along the wall; beyond the last row, as there
  const auto c = written("first -10 2\nfirst 0 3\nfirst 20 5\nseparation 70 0.6 8\nreattachment 125 0.4 5\nreattachment 130 0.2 1\n");
  const auto h = c.first_cells(50);
  CHECK(near(h(40), 2e-3) && near(h(50), 3e-3) && near(h(70), 5e-3) && near(h(500), 5e-3) && near(h(0), 2e-3));
  const auto sizes = c.separated([](double x) { return 2 * x; }, 4, true);
  CHECK(sizes.size() == 3);
  CHECK(sizes[0].at == 140 && near(sizes[0].size, 0.15) && sizes[0].band == 8);
  CHECK(sizes[1].at == 250 && near(sizes[1].size, 0.1) && sizes[1].band == 5);
  CHECK(sizes[2].at == 260 && near(sizes[2].size, 0.05) && sizes[2].band == 1);
  // a flow that does not reattach on the body, or does not separate
  const auto half = written("separation 70 0.6 8\n");
  const auto same = [](double x) { return x; };
  CHECK(half.separated(same, 1, false).size() == 1);
  CHECK(refuses([&] { half.separated(same, 1, true); }, "the case file has no reattachment"));
  CHECK(written("fillet 1\n").separated(same, 1, false).empty());
}

} // namespace

int main(int argc, char ** argv)
{
  return run_tests(argc, argv, {{"rows by their name", rows}, {"the stream and the solver's numbers", solver}, {"places on the wall", wall}});
}
