// The spacing law: what is asked of the first cell, of the growth and of the cells at a shock is what comes out, or it refuses.
// The bars were agreed on 2026-12-28, before the code was written.

#include "check.h"
#include "generator.h"
#include "spacing.h"

#include <cmath>
#include <cstdio>

using namespace libMesh;
using namespace meshgen;

namespace
{

struct Found
{
  double growth = 1, largest = 0, at_shock = 0;
};

Found look(const std::vector<Real> & s, double shock = -1)
{
  Found f;
  for (std::size_t j = 1; j < s.size(); ++j)
    {
      const double cell = s[j] - s[j - 1];
      CHECK(cell > 0);
      f.largest = std::max(f.largest, cell);
      if (j > 1)
        f.growth = std::max({f.growth, cell / (s[j - 1] - s[j - 2]), (s[j - 1] - s[j - 2]) / cell});
      if (s[j - 1] <= shock && s[j] >= shock)
        f.at_shock = std::max(f.at_shock, cell);
    }
  return f;
}

void asked(const Parallel::Communicator &)
{
  std::printf("  layers  split  shock cell   first/asked - 1   growth/asked - 1   at the shock/asked   largest\n");
  for (const unsigned int split : {1u, 2u, 8u})
    for (const unsigned int layers : {80u, 100u, 125u, 200u})
      for (const double cell : {0., 2.4e-4, 1.2e-4})
        {
          Spacing law{4.62e-6, 1.1, layers, split, {}};
          const double length = 0.03847, shock = 0.022;
          if (cell > 0)
            law.near = Spacing::Near{shock, cell};
          std::vector<Real> s;
          try
            {
              s = heights(law, length);
            }
          catch (const std::invalid_argument & e)
            {
              std::printf("  %4u %6u %12.2g   refused: %s\n", layers, split, cell, e.what());
              // the number it names is enough, and one fewer is not
              const std::string text = e.what();
              Spacing more = law;
              more.layers = std::stoul(text.substr(text.find("needs ") + 6));
              CHECK(more.layers > layers && heights(more, length).size() == more.layers * split + 1);
              CHECK(meshgen::fewest_layers(law, length) == more.layers);
              more.layers -= 1;
              CHECK(refuses([&] { heights(more, length); }, "needs " + std::to_string(more.layers + 1)));
              continue;
            }
          CHECK(s.size() == layers * split + 1 && s.front() == 0 && s.back() == length);
          CHECK(meshgen::fewest_layers(law, length) <= layers);
          std::vector<Real> named;
          for (std::size_t j = 0; j < s.size(); j += split)
            named.push_back(s[j]);
          const auto coarse = look(named, shock), fine = look(s, shock);
          std::printf("  %4u %6u %12.2g %17.1e %18.1e %20.3f %9.2e\n", layers, split, cell, named[1] / law.first - 1,
                      coarse.growth / law.growth - 1, cell > 0 ? coarse.at_shock / cell : 0, coarse.largest);
          CHECK(std::abs(named[1] / law.first - 1) < 1e-6);
          CHECK(coarse.growth <= law.growth * (1 + 1e-9) && fine.growth <= std::pow(law.growth, 1. / split) * (1 + 1e-9));
          if (cell > 0)
            {
              CHECK(coarse.at_shock <= cell);
              for (std::size_t j = 1; j < named.size(); ++j) // everywhere in the band
                if (named[j - 1] >= shock - 2 * cell && named[j] <= shock + 2 * cell)
                  CHECK(named[j] - named[j - 1] <= cell);
            }
        }
}

/// Without a shock and with one far size, the law has a closed form where the cap is far away: heights grow by the rate alone.
void theory(const Parallel::Communicator &)
{
  Sizes sizes(1, 1.2);
  sizes.want(0, 1e-3);
  const double a = std::log(1.2);
  CHECK(std::abs(sizes.count() - std::log(1 + a / 1e-3) / a) < 1e-11 * sizes.count());
  for (const double t : {0.3, 1., 7.7, 20., 27.})
    CHECK(std::abs(sizes.place(t) / (1e-3 / a * std::expm1(a * t)) - 1) < 1e-11);
  Sizes alike(3, 1.2);
  alike.cap(0.25);
  CHECK(std::abs(alike.count() - 12) < 1e-12 && std::abs(alike.place(5) - 1.25) < 1e-13);
  // a target near the far end is the mirror image of one near the first
  Sizes one(2, 1.15), two(2, 1.15);
  one.want(0.3, 0.01, 0.05), two.want(1.7, 0.01, 0.05);
  one.cap(0.1), two.cap(0.1);
  CHECK(std::abs(one.count() - two.count()) < 1e-10 * one.count());
  for (const double at : {0.001, 0.29, 0.31, 1.3, 1.999})
    CHECK(std::abs(one.place(one.cells(at)) - at) < 1e-12);
  CHECK(std::abs(one.place(9) + two.place(two.count() - 9) - 2) < 1e-10);
}

/// The layers move smoothly from column to column, also where a shock leaves through the outer boundary.
void steadily(const Parallel::Communicator &)
{
  std::vector<double> rate;
  std::vector<Real> last;
  const double by = 1e-3;
  double jump = 0, most = 0;
  std::vector<double> before(41, 0);
  for (int k = 0; k <= 600; ++k)
    {
      Spacing law{1e-5, 1.12, 130, 1, Spacing::Near{0.6 + by * k, 4e-3}}; // from 0.6 to 1.2 on a column of length 1
      const auto s = heights(law, 1);
      if (k > 0)
        for (int j = 0; j <= 40; ++j)
          {
            const double move = (s[2 * j] - last[2 * j]) / by;
            most = std::max(most, std::abs(move));
            if (k > 1)
              jump = std::max(jump, std::abs(move - before[j]));
            before[j] = move;
          }
      last = s;
    }
  std::printf("  a shock moved from 0.6 to 1.2: a layer moves by at most %.2f of that, and its rate changes by %.3f a step\n", most, jump);
  CHECK(most < 1.5 && jump < 0.1);
}

void targets(const Parallel::Communicator &)
{
  // Re = density speed height / viscosity, with a wall state that varies as a cosine squared
  const auto density = [](double s) { return 0.076 * (0.07 + 0.93 * std::pow(std::cos(s), 2)); };
  for (const double s : {0., 0.5, 1.2})
    {
      const double h = first_cell(5, density(s), 737, 5.3e-5);
      CHECK(std::abs(density(s) * 737 * h / 5.3e-5 - 5) < 1e-14 * 5);
      const auto y = heights({h, 1.1, 120, 2, {}}, 0.04);
      CHECK(std::abs(density(s) * 737 * y[2] / 5.3e-5 / 5 - 1) < 1e-6);
    }
  const auto f = stations({0, 1, 2, 3}, {1e-6, 1e-6, 1e-5, 4e-5});
  CHECK(std::abs(f(1) / 1e-6 - 1) < 1e-14 && std::abs(f(2) / 1e-5 - 1) < 1e-14 && f(-1) == f(0) && f(9) == f(3));
  for (double s = 0; s < 3; s += 0.01)
    CHECK(f(s + 0.01) >= f(s) * (1 - 1e-14) && f(s) >= 1e-6 * (1 - 1e-14) && f(s) <= 4e-5 * (1 + 1e-14));
  CHECK(std::abs(f(0.5) / 1e-6 - 1) < 1e-14);
  // level at its ends: a half's mirror image goes on smoothly
  const auto g = stations({0, 1, 2}, {1e-6, 3e-6, 1e-5});
  CHECK(g(1e-4) / 1e-6 - 1 < 1e-7 && 1 - g(2 - 1e-4) / 1e-5 < 1e-7);
}

void refusals(const Parallel::Communicator &)
{
  CHECK(refuses([] { heights({1e-6, 1.01, 50, 1, {}}, 1); }, "needs"));
  CHECK(refuses([] { heights({0.02, 1.1, 100, 1, {}}, 1); }, "no room"));
  CHECK(refuses([] { heights({0.00999, 1.1, 100, 1, {}}, 1); }, "too many layers"));
  CHECK(refuses([] { heights({0, 1.1, 100, 1, {}}, 1); }, "first cell above 0"));
  CHECK(refuses([] { heights({1e-3, 1, 100, 1, {}}, 1); }, "growth above 1"));
  CHECK(refuses([] { heights({1e-3, 1.1, 0, 1, {}}, 1); }, "one or more"));
  CHECK(refuses([] { heights({1e-3, 1.1, 100, 1, Spacing::Near{0.5, 0}}, 1); }, "above 0"));
  CHECK(refuses([] { Sizes(1, 1.1).count(); }, "no cell size"));
  CHECK(refuses([] { stations({0, 1}, {1, 0}); }, "above 0"));
  CHECK(refuses([] { stations({0, 0}, {1, 1}); }, "increase"));
}

} // namespace

int main(int argc, char ** argv)
{
  return run_tests(argc, argv, {{"what is asked", asked},
                                {"closed forms", theory},
                                {"from column to column", steadily},
                                {"the first cell along the wall", targets},
                                {"refusals", refusals}});
}
