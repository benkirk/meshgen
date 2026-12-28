// Linear panels against fields known in closed form. The bars were agreed on 2026-12-28, before the code was written.

#include "check.h"
#include "exact.h"
#include "panels.h"

#include <cstdio>

using namespace libMesh;
using meshgen::Panels;

namespace
{

constexpr double heights[] = {1e-4, 1e-2, 0.1, 0.3, 1}; // above the wall, in panels

double order(double coarse, double fine) { return std::log2(coarse / fine); }

std::vector<Point> circle(int n, Complex middle = 0, double radius = 1, int way = 1)
{
  std::vector<Point> v;
  for (int i = 0; i < n; ++i)
    v.push_back(space(middle + std::polar(radius, way * 2 * pi * i / n)));
  return v;
}

// The ellipse of half axes 2 and 1 alone in free space, with a source of 1: the field is mu, less its value on the wall.
void an_ellipse_alone(const Parallel::Communicator &)
{
  const double c = std::sqrt(3.), mu0 = std::atanh(0.5);
  const auto w = [&](Complex z) { return std::acosh(z / c); };
  double before[6] = {};
  for (const int n : {32, 64, 128, 256}) // panels on the half
    {
      std::vector<Point> v;
      for (int i = 0; i < 2 * n; ++i)
        v.push_back(space(c * std::cosh(Complex(mu0, pi * i / n))));
      const Panels panels({{v, 0}}, 1);
      double off[6] = {};
      for (int i = 0; i < 2 * n; ++i)
        {
          const Complex z = plane(v[i]), d = std::sinh(Complex(mu0, pi * i / n));
          const double panel = (v[(i + 1) % (2 * n)] - v[i]).norm();
          CHECK(std::abs(panels.value(v[i])) < 1e-11);
          for (int h = 0; h < 5; ++h)
            {
              const Complex p = z + heights[h] * panel * d / std::abs(d);
              off[h] = std::max(off[h], angle(plane(panels.gradient(space(p))), std::conj(1. / std::sinh(w(p)))));
            }
          const Complex far = std::polar(30., pi * i / n);
          off[5] = std::max(off[5], std::abs(panels.value(space(far)) - (w(far).real() - mu0)));
        }
      std::printf("  %3d on the half: direction, degrees, by height", n);
      for (int h = 0; h < 5; ++h)
        std::printf(" %9.3g", off[h]);
      std::printf("   potential far away %9.3g", off[5]);
      if (n > 32)
        {
          std::printf("   orders");
          for (int h = 0; h < 6; ++h)
            std::printf(" %5.2f", order(before[h], off[h]));
        }
      std::printf("\n");
      for (int h = 0; h < 6; ++h)
        {
          if (n >= 128)
            CHECK(order(before[h], off[h]) >= 1.8);
          if (n == 128 && h < 5)
            CHECK(off[h] <= 0.0075);
          before[h] = off[h];
        }
    }
}

// Two outlines at two values, and no net source. Not one of the bars.
void between_circles(const Parallel::Communicator &)
{
  const Circles c;
  double before[2] = {};
  for (const int n : {64, 128, 256})
    {
      const Panels panels({{circle(n), 0}, {circle(n, c.e, c.rho), 1}}, 0);
      double off[2] = {};
      for (int i = 0; i < n; ++i)
        {
          const Complex z = std::polar(1.07, 2 * pi * i / n);
          off[0] = std::max(off[0], angle(plane(panels.gradient(space(z))), c.grad(z)));
          off[1] = std::max(off[1], std::abs(panels.value(space(z)) - c.phi(z)));
        }
      if (n > 64)
        for (int k = 0; k < 2; ++k)
          CHECK(order(before[k], off[k]) >= 1.8);
      std::copy(off, off + 2, before);
    }
}

// The gradient is the value's own, on every side of a panel; and the way round an outline is given does not matter.
void the_gradient_is_the_slope(const Parallel::Communicator &)
{
  const Panels one({{circle(7), 0.5}}, 2), other({{circle(7, 0, 1, -1), 0.5}}, 2);
  const double h = 1e-5;
  for (int i = 0; i < 40; ++i)
    for (const double r : {0.5, 1.05, 3.})
      {
        const Point p = space(std::polar(r, 0.1 + i * pi / 20)), dx(h), dy(0, h);
        const RealGradient slope((one.value(p + dx) - one.value(p - dx)) / (2 * h),
                                 (one.value(p + dy) - one.value(p - dy)) / (2 * h));
        CHECK((one.gradient(p) - slope).norm() < 1e-7);
        CHECK((one.gradient(p) - other.gradient(p)).norm() < 1e-11);
        CHECK(std::abs(one.value(p) - other.value(p)) < 1e-11);
      }
}

void refusals(const Parallel::Communicator &)
{
  CHECK(refuses([] { Panels({{circle(2), 0}}, 1); }, "three vertices"));
  auto twice = circle(5);
  twice.push_back(twice.front());
  CHECK(refuses([&] { Panels({{twice, 0}}, 1); }, "at one place"));
}

} // namespace

int main(int argc, char ** argv)
{
  return run_tests(argc, argv,
                   {{"an ellipse alone: heights 1e-4, 1e-2, 0.1, 0.3 and 1 panel", an_ellipse_alone},
                    {"between circles", between_circles},
                    {"the gradient is the slope", the_gradient_is_the_slope},
                    {"refusals", refusals}});
}
