// A tracer for the tests alone: lines of a nodal field from every wall node of a layered mesh to its last layer, in index
// space, layer by layer. Kept apart from the generator's own, src/lines.h, as a check that shares nothing with it.

#ifndef MESHGEN_TEST_TRACE_H
#define MESHGEN_TEST_TRACE_H

#include "columns.h"
#include "exact.h"

#include <algorithm>
#include <array>
#include <vector>

/// Nodal values between the nodes: cubics through four columns and four layers.
class Between
{
public:
  Between(const meshgen::Columns & c) : columns(c) {}

  struct Weights
  {
    int start;
    std::array<double, 4> value, slope;
  };

  /// for the place x in the cell from `cell` to cell + 1, among n nodes
  static Weights weights(double x, int cell, int n)
  {
    Weights w{std::clamp(cell - 1, 0, n - 4), {}, {}};
    const double s = x - w.start;
    for (int k = 0; k < 4; ++k)
      {
        double v = 1, d = 0;
        for (int m = 0; m < 4; ++m)
          if (m != k)
            {
              d = (d * (s - m) + v) / (k - m);
              v *= (s - m) / (k - m);
            }
        w.value[k] = v;
        w.slope[k] = d;
      }
    return w;
  }

  Weights along(double xi) const
  {
    return weights(xi, std::clamp(int(xi), 0, int(columns.across) - 2), columns.across);
  }
  Weights upward(double eta, int cell) const { return weights(eta, cell, columns.up); }

  template <class T>
  T sum(const std::vector<T> & f, const Weights & i, const std::array<double, 4> & wi, const Weights & j,
        const std::array<double, 4> & wj) const
  {
    T s{};
    for (int b = 0; b < 4; ++b)
      for (int a = 0; a < 4; ++a)
        s += f[columns.node(i.start + a, j.start + b)] * (wi[a] * wj[b]);
    return s;
  }

  template <class T>
  T at(const std::vector<T> & f, double xi, int layer) const
  {
    const auto i = along(xi), j = upward(layer, std::min(layer, int(columns.up) - 2));
    return sum(f, i, i.value, j, j.value);
  }

  const meshgen::Columns columns;
};

/// index[i][j]: where, in columns, the line from wall node i crosses layer j.
inline std::vector<std::vector<double>> trace(const Between & mesh, const std::vector<Complex> & X, std::vector<Complex> G)
{
  for (auto & g : G)
    g /= std::abs(g);
  const auto cross = [](Complex a, Complex b) { return (std::conj(a) * b).imag(); };
  const double last = mesh.columns.across - 1;
  std::vector<std::vector<double>> index;
  for (unsigned int start = 0; start < mesh.columns.across; ++start)
    {
      double xi = start;
      auto & line = index.emplace_back(1, xi);
      for (int cell = 0; cell + 1 < int(mesh.columns.up); ++cell)
        {
          const auto rate = [&](double x, double eta) {
            const auto i = mesh.along(std::clamp(x, 0., last)), j = mesh.upward(eta, cell);
            const Complex a = mesh.sum(X, i, i.slope, j, j.value), b = mesh.sum(X, i, i.value, j, j.slope),
                          g = mesh.sum(G, i, i.value, j, j.value);
            return cross(g, b) / cross(a, g);
          };
          const double h = 0.5;
          for (int half = 0; half < 2; ++half)
            {
              const double eta = cell + half * h, k1 = rate(xi, eta), k2 = rate(xi + h / 2 * k1, eta + h / 2),
                           k3 = rate(xi + h / 2 * k2, eta + h / 2), k4 = rate(xi + h * k3, eta + h);
              xi = std::clamp(xi + h * (k1 + 2 * k2 + 2 * k3 + k4) / 6, 0., last);
            }
          line.push_back(xi);
        }
    }
  return index;
}

#endif
