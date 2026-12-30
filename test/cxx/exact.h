// Fields known in closed form, as in python/meshgen/exact.py. Points are complex numbers x + iy, gradients likewise. psi is
// the conjugate function: constant along a line.

#ifndef MESHGEN_TEST_EXACT_H
#define MESHGEN_TEST_EXACT_H

#include "libmesh/libmesh.h"
#include "libmesh/point.h"

#include <cmath>
#include <complex>

using Complex = std::complex<double>;

using libMesh::pi;

inline Complex plane(const libMesh::TypeVector<double> & p) { return {p(0), p(1)}; }
inline libMesh::Point space(Complex z) { return {z.real(), z.imag()}; }

/// the angle between two directions, in degrees
inline double angle(Complex a, Complex b) { return std::abs(std::arg(a * std::conj(b))) * 180 / pi; }

/// Between the unit circle, where phi is 0, and the circle of radius rho about e > 0, where it is 1: a Moebius map makes the
/// two concentric. The gap is 0.15 at the nose, z = -1, and 0.70 at the rear.
struct Circles
{
  double e = 0.277, rho = 1.427, p, q, r1, scale;

  Circles()
  {
    const double b = (1 + e * e - rho * rho) / (2 * e), root = std::sqrt(b * b - 1);
    p = b < 0 ? b + root : b - root;
    q = b < 0 ? b - root : b + root;
    r1 = std::abs((1 - p) / (1 - q));
    scale = std::log(std::abs((e + rho - p) / (e + rho - q)) / r1);
  }
  Complex w(Complex z) const { return (z - p) / (z - q); }
  double phi(Complex z) const { return std::log(std::abs(w(z)) / r1) / scale; }
  Complex grad(Complex z) const { return std::conj(1. / (z - p) - 1. / (z - q)) / scale; }
  /// psi at a less psi at b, for two points less than half a turn apart
  double across(Complex a, Complex b) const { return std::arg(w(a) / w(b)) / scale; }

  // straight columns along the wall's normal; t goes from 0 at the nose to 1 at the rear
  Complex wall(double t) const { return t == 0 ? -1 : t == 1 ? 1 : std::polar(1., pi * (1 - t)); }
  Complex outer(double t) const
  {
    const Complex n = wall(t), d = n - e;
    const double c = (d * std::conj(n)).real();
    return n + n * (-c + std::sqrt(c * c - std::norm(d) + rho * rho));
  }
};

/// Between the ellipse of half axes 2 and 1 and a confocal one, of half axes 2.78 and 2.17: z = c cosh(mu + i nu).
struct Ellipses
{
  double c = std::sqrt(3.), mu0 = std::atanh(0.5), depth = 0.5;

  Complex w(Complex z) const { return std::acosh(z / c); }
  double phi(Complex z) const { return (w(z).real() - mu0) / depth; }
  Complex grad(Complex z) const { return std::conj(1. / (c * std::sinh(w(z)))) / depth; }
  double across(Complex a, Complex b) const { return std::remainder((w(a) - w(b)).imag(), 2 * pi) / depth; }

  Complex at(double mu, double t) const
  {
    const Complex z = c * std::cosh(Complex(mu, pi * (1 - t)));
    return t == 0 || t == 1 ? z.real() : z;
  }
  Complex wall(double t) const { return at(mu0, t); }
  Complex outer(double t) const { return at(mu0 + depth, t); }
};

/// Im z^lam above a wall that turns at z = 0, on the half between the x axis and the bisector; `half` is half the angle
/// that the fluid fills. Under 90 degrees the corner is a compression corner, over it a convex one.
struct Corner
{
  double half, lam;

  explicit Corner(double degrees) : half(degrees * pi / 180), lam(pi / (2 * half)) {}
  Complex w(Complex z) const { return z == Complex(0) ? 0 : std::polar(std::pow(std::abs(z), lam), lam * std::arg(z)); }
  Complex z(Complex w) const { return std::polar(std::pow(std::abs(w), 1 / lam), std::arg(w) / lam); }
  Complex grad(Complex z) const
  {
    return std::polar(lam * std::pow(std::abs(z), lam - 1), pi / 2 - (lam - 1) * std::arg(z));
  }
};

/// The linear form of the smoothed eikonal: e^2 lap(w) = w, w 1 on the wall at r = R1 and no flux at r = R2, which may be the smaller. In 1 dimension r is a height
/// and the wall is flat; in 2 and 3 the wall is a circle and a sphere. By its logarithm, so that nothing is lost where w is small.
struct Smoothing
{
  int dim;
  double e, R1 = 1, R2 = 2;

  double d(double r) const { return e * (log_u(R1) - log_u(r)); } ///< -e ln w
  double w(double r) const { return std::exp(-d(r) / e); }

private:
  double log_u(double r) const
  {
    if (dim == 2) // the sum of I0 and K0 of r/e that has no slope at R2
      return std::log(std::cyl_bessel_i(0, r / e) * std::cyl_bessel_k(1, R2 / e) + std::cyl_bessel_k(0, r / e) * std::cyl_bessel_i(1, R2 / e));
    // cosh(t) - c sinh(t), in 3 dimensions over r
    const double t = (R2 - r) / e, far = std::abs(t), c = dim == 3 ? std::copysign(e / R2, t) : 0;
    return far + std::log((1 - c) / 2 + (1 + c) / 2 * std::exp(-2 * far)) - (dim == 3 ? std::log(r) : 0);
  }
};

#endif
