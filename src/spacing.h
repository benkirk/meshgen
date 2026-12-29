// How large the cells along a line are to be, and where that puts the layers.
//
// A target asks for a size at one place; away from it, on both sides, the size asked for grows with the distance, at the rate
// that makes each cell `growth` times the one before. The size at a place is the smooth least of what all the targets ask and
// of one largest size. Two neighbouring cells then never differ by more than `growth`, in either direction, and no cell inside
// a target's band is larger than the target. Nothing here knows of the plane: the same law serves a line in 3D.

#ifndef MESHGEN_SPACING_H
#define MESHGEN_SPACING_H

#include "libmesh/libmesh_common.h"

#include <functional>
#include <limits>
#include <optional>
#include <vector>

namespace meshgen
{

/// Cells along a length, by the sizes wanted.
class Sizes
{
public:
  using Real = libMesh::Real;

  Sizes(Real length, Real growth);

  /// Cells of `size` within `band` of the place `at`, which may lie beyond the ends.
  void want(Real at, Real size, Real band = 0);

  /// The largest size anywhere.
  void cap(Real size);

  /// The same, where it changes along the way. The change is the caller's: `growth` does not limit it.
  void cap(std::function<Real(Real)> size);

  Real size(Real at) const;    ///< at a place
  Real count() const;          ///< the cells it takes, not a whole number
  Real place(Real cells) const; ///< the place so many cells from the start
  Real cells(Real place) const; ///< the cells from the start to a place

private:
  void prepare() const;
  Real density(Real at) const;
  Real cells_between(Real from, Real to) const;

  struct Target
  {
    Real at, size, band;
  };
  Real length, slope, largest = std::numeric_limits<Real>::infinity();
  std::function<Real(Real)> varying;
  std::vector<Target> targets;
  mutable std::vector<Real> knots, below; ///< places, and the cells below each; empty until they are needed
};

/// The layers of one column.
struct Spacing
{
  libMesh::Real first = 0;     ///< the height of the first cell
  libMesh::Real growth = 1.1;  ///< the largest ratio between neighbouring cells
  unsigned int layers = 0;     ///< how many
  /// Several layers may stand for one: a mesh with `split` times the layers asked for, in which every split-th layer has the
  /// first height, growth and sizes above. For a family of nested meshes.
  unsigned int split = 1;

  /// Cells no larger than `size` where the column crosses a shock.
  struct Near
  {
    libMesh::Real at;        ///< the distance from the wall; beyond the column's end it still counts, less and less
    libMesh::Real size;
    libMesh::Real cells = 2; ///< for so many cells on each side
  };
  std::optional<Near> near;
};

/// The distances from the wall of the layers * split + 1 nodes of a column of this length. The first cell is as asked; the
/// largest size is what makes the last node come out at the end. Throws, naming the number, if it would take more layers, or if
/// there are too many for cells no smaller than the first.
std::vector<libMesh::Real> heights(const Spacing & spacing, libMesh::Real length);

/// The fewest layers with which heights() can meet the first cell, the growth and the size near a shock.
unsigned int fewest_layers(const Spacing & spacing, libMesh::Real length);

/// The height that has a given cell Reynolds number at a wall, by the speed of sound: Re = density * speed * height / viscosity.
inline libMesh::Real first_cell(libMesh::Real reynolds, libMesh::Real density, libMesh::Real speed, libMesh::Real viscosity)
{
  return reynolds * viscosity / (density * speed);
}

} // namespace meshgen

#endif
