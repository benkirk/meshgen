// A measured front as a curve, against fronts that are known between their points: a wedge's, straight, and a parabola's, round.

#include "check.h"
#include "front.h"

#include <cmath>

using namespace meshgen;

namespace
{

void fronts(const libMesh::Parallel::Communicator &)
{
  // a straight front is itself, between its points and past them
  const Front wedge({{1, 0.5}, {4, 2}, {5, 2.5}});
  double off = 0;
  for (int k = 0; k <= 100; ++k)
    off = std::max(off, std::abs(wedge(0.1 * k) - 0.05 * k));
  CHECK(off < 1e-14);
  CHECK(wedge(0) == 0 && wedge(-1) == 0);
  // past the last point, the slope over the last two spans, and no jump there
  const Front bent({{1, 1}, {2, 1.5}, {3, 3}, {4, 3.5}});
  CHECK(std::abs(bent(6) - (3.5 + 2 * (3.5 - 1.5) / 2)) < 1e-14 && std::abs(bent(4 + 1e-9) - bent(4)) < 1e-8);
  for (const Complex p : {Complex(1, 1), Complex(2, 1.5), Complex(3, 3), Complex(4, 3.5)})
    CHECK(std::abs(bent(p.real()) - p.imag()) < 1e-14);
  // a parabola's radius grows as the root of the distance: from any start, by few points, it is itself
  std::vector<Complex> p;
  const double start = -0.8, radius = 3;
  for (const double x : {0.1, 0.5, 2., 5., 10.})
    p.push_back({start + x, std::sqrt(2 * radius * x)});
  const Front round(p, start, true);
  off = 0;
  for (int k = 0; k <= 100; ++k)
    off = std::max(off, std::abs(round(0.1 * k) - std::sqrt(2 * radius * 0.1 * k)));
  CHECK(off < 1e-13);
  CHECK(refuses([] { Front({{1, 1}, {2, 2}}); }, "three points or more"));
  CHECK(refuses([] { Front({{1, 1}, {3, 2}, {2, 3}}); }, "go downstream"));
  CHECK(refuses([] { Front({{1, 1}, {2, 2}, {3, 3}}, 1.5); }, "go downstream"));
}

void drawings(const libMesh::Parallel::Communicator &)
{
  // the parabola drawn: on itself, square to the axis at its nose, with its radius there
  const double from = -0.5, to = 8, radius = 3;
  const auto o = drawn([&](double x) { return std::sqrt(2 * radius * x); }, from, to, true);
  double off = 0;
  for (int k = 0; k <= 1000; ++k)
    {
      const Complex z = o.at(o.length() * k / 1000);
      off = std::max(off, std::abs(z.real() - from - z.imag() * z.imag() / (2 * radius)));
    }
  CHECK(off < 1e-6);
  CHECK(std::abs(o.at(0) - from) < 1e-14 && std::abs(o.at(o.length()).real() - to) < 1e-13);
  CHECK(std::abs(std::arg(o.along(0) / Complex(0, 1))) < 1e-9 && std::abs(o.curvature(0) * radius + 1) < 1e-3);
  // a straight one, off the axis
  const auto line = drawn([](double x) { return 1 + x / 2; }, 2, 4, false);
  CHECK(std::abs(line.at(0) - Complex(2, 1)) < 1e-14 && std::abs(line.at(line.length()) - Complex(4, 2)) < 1e-14 && std::abs(line.length() - std::sqrt(5)) < 1e-12);
  CHECK(refuses([] { drawn([](double) { return 1.; }, 2, 2, false); }, "downstream"));
}

} // namespace

int main(int argc, char ** argv) { return run_tests(argc, argv, {{"a front through points", fronts}, {"a front drawn", drawings}}); }
