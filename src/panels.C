#include "panels.h"

#include "libmesh/dense_matrix.h"
#include "libmesh/dense_vector.h"

#include <stdexcept>

namespace meshgen
{

using libMesh::Point;
using libMesh::Real;

// On a panel from 0 to L, seen from s in the panel's own axes, with e = s - L:
//   the integral of   ln(s - t) dt  is  f0 = s ln s - e ln e - L
//   the integral of t ln(s - t) dt  is  f1 = s f0 - (s^2 ln s / 2 - s^2 / 4 - e^2 ln e / 2 + e^2 / 4)
// and the potential is the real part.
Panels::Pair Panels::potential(const Panel & panel, Complex z)
{
  const Real L = panel.length;
  const Complex s = (z - panel.start) * std::conj(panel.along), e = s - L;
  const auto log = [](Complex x) { return x == Complex(0) ? Complex(0) : std::log(x); }; // x ln x is 0 at 0
  const Complex ls = log(s), le = log(e), f0 = s * ls - e * le - L,
                f1 = s * f0 - (0.5 * s * s * ls - 0.25 * s * s - 0.5 * e * e * le + 0.25 * e * e);
  const Real to = f1.real() / L;
  return {f0.real() - to, to};
}

Panels::Panels(const std::vector<Outline> & outlines, Real net)
{
  std::vector<Real> values;
  for (const auto & outline : outlines)
    {
      const auto & v = outline.vertices;
      if (v.size() < 3)
        throw std::invalid_argument("an outline has three vertices or more");
      const std::size_t first = values.size();
      for (std::size_t k = 0; k < v.size(); ++k)
        {
          const std::size_t next = (k + 1) % v.size();
          const Complex a(v[k](0), v[k](1)), b(v[next](0), v[next](1));
          const Real length = std::abs(b - a);
          if (!(length > 0))
            throw std::invalid_argument("two neighbouring vertices of an outline are at one place");
          panels.push_back({a, (b - a) / length, length, first + k, first + next});
          values.push_back(outline.value);
        }
    }
  // the strengths at the vertices and the free constant; the last equation fixes the total source
  const unsigned int n = values.size();
  libMesh::DenseMatrix<Real> A(n + 1, n + 1);
  libMesh::DenseVector<Real> b(n + 1), x(n + 1);
  for (const auto & panel : panels)
    {
      for (const auto & at : panels)
        {
          const auto [from, to] = potential(panel, at.start);
          A(at.from, panel.from) += from;
          A(at.from, panel.to) += to;
        }
      A(n, panel.from) += panel.length / 2;
      A(n, panel.to) += panel.length / 2;
    }
  for (unsigned int i = 0; i < n; ++i)
    {
      A(i, n) = 1;
      b(i) = values[i];
    }
  b(n) = net;
  A.lu_solve(b, x);
  for (unsigned int i = 0; i < n; ++i)
    strength.push_back(x(i));
  constant = x(n);
}

Real Panels::value(const Point & p) const
{
  Real sum = constant;
  for (const auto & panel : panels)
    {
      const auto [from, to] = potential(panel, {p(0), p(1)});
      sum += from * strength[panel.from] + to * strength[panel.to];
    }
  return sum;
}

libMesh::RealGradient Panels::gradient(const Point & p) const
{
  Complex sum = 0; // d/dx - i d/dy
  for (const auto & panel : panels)
    {
      const Complex s = (Complex(p(0), p(1)) - panel.start) * std::conj(panel.along);
      const Complex g = std::log(s / (s - panel.length)); // the angle the panel is seen under, and the log of distances
      const Real q = strength[panel.from], rise = (strength[panel.to] - q) / panel.length;
      sum += (g * q + (s * g - panel.length) * rise) * std::conj(panel.along);
    }
  return {sum.real(), -sum.imag()};
}

} // namespace meshgen
