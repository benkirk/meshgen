// The field between two confocal ellipsoids, exactly: their squared semi-axes differ by one number t, and so do those of every level of the field between them. For three
// equal axes it is the field between two spheres.

#ifndef MESHGEN_TEST_CONFOCAL_H
#define MESHGEN_TEST_CONFOCAL_H

#include "libmesh/point.h"

#include <algorithm>
#include <cmath>
#include <vector>

struct Confocal
{
  using Point = libMesh::Point;

  Point axes;  ///< the inner one's semi-axes
  double t;    ///< the outer one's squares are larger by this

  double square(int i) const { return axes(i) * axes(i); }

  /// The outer one's semi-axes
  Point around() const { return Point(std::sqrt(square(0) + t), std::sqrt(square(1) + t), std::sqrt(square(2) + t)); }

  /// By how much the squares are larger for the ellipsoid through x
  double level(const Point & x) const
  {
    double low = -std::min({square(0), square(1), square(2)}), high = x.norm_sq();
    for (int k = 0; k < 200; ++k)
      {
        const double m = (low + high) / 2;
        double f = -1;
        for (int i = 0; i < 3; ++i)
          f += x(i) * x(i) / (square(i) + m);
        (f > 0 ? low : high) = m;
      }
    return (low + high) / 2;
  }

  /// The direction in which the field grows at x: the normal of its level
  Point way(const Point & x) const
  {
    const double l = level(x);
    return Point(x(0) / (square(0) + l), x(1) / (square(1) + l), x(2) / (square(2) + l)).unit();
  }

  /// Where the line from the wall's point X is, on the level l
  Point line(const Point & X, double l) const
  {
    Point x;
    for (int i = 0; i < 3; ++i)
      x(i) = X(i) * std::sqrt(1 + l / square(i));
    return x;
  }

  /// The field: the integral from 0 to the level of dl / sqrt((a^2 + l)(b^2 + l)(c^2 + l)), as a part of the whole. By Gauss's rule of five points on 40 parts.
  double phi(const Point & x) const { return part(level(x)) / part(t); }

private:
  double part(double end) const
  {
    static constexpr double at[3] = {0, 0.5384693101056831, 0.9061798459386640}, w[3] = {0.5688888888888889, 0.4786286704993665, 0.2369268850561891};
    double sum = 0;
    const double h = end / 40;
    for (int k = 0; k < 40; ++k)
      for (int g = -2; g <= 2; ++g)
        {
          const double l = h * (k + 0.5 + (g < 0 ? -1 : 1) * at[std::abs(g)] / 2);
          sum += w[std::abs(g)] * h / 2 / std::sqrt((square(0) + l) * (square(1) + l) * (square(2) + l));
        }
    return sum;
  }
};

inline const Confocal ellipsoids{{2, 1, 0.7}, 3.51}; ///< the sprint's: the outer one's semi-axes are 2.74, 2.12 and 2
inline const Confocal spheres{{1, 1, 1}, 3};         ///< radii 1 and 2

#endif
