// What is measured on a layered mesh, on meshes whose measures are known by hand.

#include "check.h"
#include "grid.h"

#include <cmath>

using namespace meshgen;

namespace
{

const double deg = std::acos(-1.) / 180;

void spacings(const libMesh::Parallel::Communicator &)
{
  CHECK(neighbours({0, 1, 2, 3}) == 1);
  CHECK(neighbours({0, 1, 3, 4}) == 2 && neighbours({0, 3, 4, 5}) == 3); // either way
  CHECK(neighbours({0, 1, 3, 4, 8}, 2) == 5. / 3 && neighbours({0, 1, 3, 4, 8}) == 4);
  CHECK(neighbours({0, 3, 4, 5, 8, 9, 12}, 2) == 1); // the others, 3, 5 and 9, are not even
  CHECK(neighbours({0, 1}) == 1);
  CHECK(refuses([] { neighbours({0, 1, 3, 4}, 2); }, "every so many"));
}

/// Upright columns at x = -5 to 5, eight layers 1 apart; layer j bends by turn(j) degrees at x = 0, and all bend by 60 at x = 3
template <class Turn>
Grid bent(const Turn & turn)
{
  Grid g;
  g.across = 11, g.up = 8;
  for (int j = 0; j < 8; ++j)
    for (int x = -5; x <= 5; ++x)
      {
        const double up = x <= 0 ? 0 : std::tan(turn(j) * deg);
        g.points.push_back({double(x), j + (x <= 3 ? up * x : up * 3 + std::tan((turn(j) - 60) * deg) * (x - 3))});
      }
  return g;
}

void corners(const libMesh::Parallel::Communicator &)
{
  // the bend falls with height, 40 degrees at the wall and 5 less with each layer, but the outer boundary's is the sharpest
  const auto g = bent([](int j) { return j == 7 ? 50. : 40. - 5 * j; });
  CHECK(std::abs(kink(g, {0, 2, 0.5}) - 35) < 1e-12); // layer 1: neither the wall nor the outer boundary, nor the bend at x = 3
  CHECK(std::abs(kink(g, {0, 2, 2.5}) - 25) < 1e-12);
  CHECK(std::abs(kink(g, {0, 10, 2.5}) - 60) < 1e-12);
  CHECK(kink(g, {0, 2, 20}) == 0);
  // one that rises: held from above
  const auto rising = bent([](int j) { return 5. * j; });
  CHECK(std::abs(kink(rising, {0, 2, 0.5, 4.5}) - 20) < 1e-12 && std::abs(kink(rising, {0, 2, 0.5}) - 30) < 1e-12);
  const auto small = g.scaled(1e-3);
  CHECK(small.across == g.across && small.up == g.up && small.at(4, 3) == g.at(4, 3) * 1e-3);
  CHECK(std::abs(kink(small, {0, 2e-3, 0.5e-3}) - 35) < 1e-9);
}

void streams(const libMesh::Parallel::Communicator &)
{
  // an outer boundary that rises at 10 degrees and then at 25, to a stream along x and to one that itself rises by 4
  Grid g;
  g.across = 3, g.up = 2;
  g.points = {0, 1, 2, Complex(0, 1), Complex(1, 1 + std::tan(25 * deg)), Complex(2, 1 + std::tan(25 * deg) + std::tan(10 * deg))};
  const auto f = facing(g, 1);
  CHECK(std::abs(f.least - 10) < 1e-12 && f.column == 1);
  CHECK(std::abs(facing(g, std::polar(1., 4 * deg)).least - 6) < 1e-12);
  require_facing(f, 9.9);
  CHECK(refuses([&] { require_facing(f, 10.1); }, "faces the stream by 10.0"));
  CHECK(refuses([&] { require_facing({std::nan(""), 0}, 6); }, "faces the stream by"));
}

} // namespace

int main(int argc, char ** argv)
{
  return run_tests(argc, argv, {{"neighbours along a wall", spacings}, {"layers over a corner", corners}, {"facing a stream", streams}});
}
