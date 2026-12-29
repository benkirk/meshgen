#include "spacing.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <string>

namespace meshgen
{

using libMesh::Real;

namespace
{

/// Gauss's rule of eight points, on -1 to 1: half of it, the rest being its mirror image
constexpr std::array<Real, 4> gauss_at{0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363},
    gauss_weight{0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763};

/// What is wanted along a column, before any largest size, with this for the first of `split` layers' own cells
Sizes wanted(const Spacing & spacing, Real length, Real first)
{
  Sizes sizes(length, std::pow(spacing.growth, Real(1) / spacing.split));
  sizes.want(0, first);
  if (spacing.near)
    sizes.want(spacing.near->at, spacing.near->size / spacing.split, spacing.near->cells * spacing.near->size);
  return sizes;
}

/// The first cell comes out a little off the size at the wall: what to ask for there to make it right, with no largest size
Real asked_first(const Spacing & spacing, Real length)
{
  Real first = spacing.first / spacing.split;
  for (int turn = 0; turn < 60; ++turn)
    {
      const Real found = wanted(spacing, length, first).place(spacing.split);
      first *= spacing.first / found;
      if (std::abs(found / spacing.first - 1) < 1e-12)
        break;
    }
  return first;
}

void check(const Spacing & spacing, Real length)
{
  if (spacing.split < 1 || !(spacing.first > 0) || !(spacing.growth > 1) || !std::isfinite(length))
    throw std::invalid_argument("layers: one or more, a first cell above 0 and a growth above 1");
}

} // namespace

unsigned int fewest_layers(const Spacing & spacing, Real length)
{
  check(spacing, length);
  if (!(spacing.first < length))
    return 1;
  return std::ceil(wanted(spacing, length, asked_first(spacing, length)).count() / spacing.split);
}

Sizes::Sizes(Real l, Real growth) : length(l), slope(std::log(growth))
{
  if (!(length > 0) || !(growth >= 1) || !std::isfinite(length) || !std::isfinite(growth))
    throw std::invalid_argument("cell sizes need a length above 0 and a growth of 1 or more");
}

void Sizes::want(Real at, Real size, Real band)
{
  if (!(size > 0) || !(band >= 0) || !std::isfinite(at) || !std::isfinite(size))
    throw std::invalid_argument("a cell size wanted must be above 0");
  targets.push_back({at, size, band});
  knots.clear();
}

void Sizes::cap(Real size)
{
  if (!(size > 0))
    throw std::invalid_argument("the largest cell size must be above 0");
  largest = size;
  below.clear();
}

void Sizes::cap(std::function<Real(Real)> size)
{
  varying = std::move(size);
  knots.clear();
}

/// Cells to a unit of length: the fourth root of the sum of the wanted sizes' inverse fourth powers. Each wanted size changes
/// by at most `slope` a unit, and so does this one's inverse.
Real Sizes::density(Real at) const
{
  const auto fourth = [](Real size) { return 1 / (size * size * size * size); };
  Real sum = (std::isinf(largest) ? 0 : fourth(largest)) + (varying ? fourth(varying(at)) : 0);
  for (const auto & t : targets)
    sum += fourth(t.size + slope * std::max(std::abs(at - t.at) - t.band, Real(0)));
  return std::sqrt(std::sqrt(sum));
}

Real Sizes::size(Real at) const { return 1 / density(at); }

Real Sizes::cells_between(Real from, Real to) const
{
  const Real middle = (from + to) / 2, half = (to - from) / 2;
  Real sum = 0;
  for (std::size_t k = 0; k < gauss_at.size(); ++k)
    sum += gauss_weight[k] * (density(middle - half * gauss_at[k]) + density(middle + half * gauss_at[k]));
  return sum * half;
}

void Sizes::prepare() const
{
  if (targets.empty() && std::isinf(largest) && !varying)
    throw std::invalid_argument("no cell size is wanted anywhere");
  if (knots.empty())
    {
      // pieces on which the density is smooth: from each target's band outward, each half as long again as the last
      knots = {0, length};
      if (varying)
        for (int k = 1; k < 256; ++k)
          knots.push_back(length * k / 256);
      for (const auto & t : targets)
        for (const int way : {-1, 1})
          {
            Real reach = 0, step = slope > 0 ? std::min(t.size / slope, length) / 2 : length;
            for (;; reach += step, step *= 1.5)
              {
                const Real at = t.at + way * (t.band + reach);
                if (way > 0 ? at >= length : at <= 0)
                  break;
                if (at > 0 && at < length)
                  knots.push_back(at);
              }
          }
      std::sort(knots.begin(), knots.end());
      knots.erase(std::unique(knots.begin(), knots.end()), knots.end());
      below.clear();
    }
  if (below.empty())
    {
      below.push_back(0);
      for (std::size_t k = 0; k + 1 < knots.size(); ++k)
        below.push_back(below.back() + cells_between(knots[k], knots[k + 1]));
    }
}

Real Sizes::count() const
{
  prepare();
  return below.back();
}

Real Sizes::cells(Real at) const
{
  prepare();
  if (at <= 0)
    return 0;
  if (at >= length)
    return below.back();
  const std::size_t k = std::upper_bound(knots.begin() + 1, knots.end() - 1, at) - knots.begin() - 1;
  return below[k] + cells_between(knots[k], at);
}

Real Sizes::place(Real cells) const
{
  prepare();
  if (cells <= 0)
    return 0;
  if (cells >= below.back())
    return length;
  const std::size_t k = std::upper_bound(below.begin() + 1, below.end() - 1, cells) - below.begin() - 1;
  Real low = knots[k], high = knots[k + 1], at = low + (high - low) * (cells - below[k]) / (below[k + 1] - below[k]);
  for (int turn = 0; turn < 60; ++turn)
    {
      const Real over = below[k] + cells_between(knots[k], at) - cells;
      (over > 0 ? high : low) = at;
      Real next = at - over / density(at);
      if (!(next > low && next < high))
        next = (low + high) / 2;
      const bool done = std::abs(next - at) <= 1e-15 * std::abs(next);
      at = next;
      if (done)
        break;
    }
  return at;
}

std::vector<Real> heights(const Spacing & spacing, Real length)
{
  const unsigned int split = spacing.split, number = spacing.layers * split;
  check(spacing, length);
  if (number < 1)
    throw std::invalid_argument("layers: one or more, a first cell above 0 and a growth above 1");
  if (!(spacing.first * spacing.layers < length))
    throw std::invalid_argument("a column of length " + std::to_string(length) + " has no room for " +
                                std::to_string(spacing.layers) + " layers no lower than the first");
  const auto refuse = [&](Real least) {
    throw std::invalid_argument("a column of length " + std::to_string(length) + " needs " +
                                std::to_string(static_cast<long>(std::ceil(least / split))) + " layers and has " +
                                std::to_string(spacing.layers));
  };
  // first with no largest size, which tells the fewest layers there can be
  Real first = asked_first(spacing, length), largest = 2 * length / number;
  if (const Real least = wanted(spacing, length, first).count(); least > number)
    refuse(least);
  for (int turn = 0; turn < 60; ++turn)
    {
      auto sizes = wanted(spacing, length, first);
      if (sizes.count() > number)
        refuse(number + 1);
      // the count falls as the largest size grows; in logarithms it is close to a straight line
      const auto excess = [&](Real size) {
        sizes.cap(size);
        return std::log(sizes.count() / number);
      };
      Real low = length / number / 2, high = largest;
      while (excess(high) > 0)
        low = high, high *= 4;
      Real a = std::log(low), b = std::log(high), fa = excess(low), fb = excess(high);
      for (int k = 0; k < 200 && fb != 0 && b - a > 1e-15 * std::abs(b); ++k)
        {
          // the false position, and halving where that is slow
          Real c = k % 3 == 2 ? (a + b) / 2 : a + (b - a) * fa / (fa - fb);
          c = std::clamp(c, a, b);
          const Real fc = excess(std::exp(c));
          if (std::abs(fc) < 1e-14)
            {
              a = b = c;
              break;
            }
          (fc > 0 ? a : b) = c;
          (fc > 0 ? fa : fb) = fc;
        }
      largest = std::exp((a + b) / 2);
      sizes.cap(largest);
      const Real found = sizes.place(split);
      if (std::abs(found / spacing.first - 1) < 1e-12)
        {
          std::vector<Real> s;
          for (unsigned int j = 0; j < number; ++j)
            s.push_back(sizes.place(j));
          s.push_back(length);
          return s;
        }
      first *= spacing.first / found;
      if (first > 100 * spacing.first)
        break;
    }
  throw std::invalid_argument("a column of length " + std::to_string(length) + " has too many layers, " +
                              std::to_string(spacing.layers) + ", for cells no lower than the first");
}

} // namespace meshgen
