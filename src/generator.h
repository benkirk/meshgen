// The generator: from a body's outline, how the outer boundary is found, and how the layers are spaced, to a family of nested
// layered meshes in the plane. One field, one set of lines, every level a sample of it.

#ifndef MESHGEN_GENERATOR_H
#define MESHGEN_GENERATOR_H

#include "grid.h"
#include "shell.h"
#include "slide.h"
#include "spacing.h"

#include "libmesh/parallel.h"

#include <functional>
#include <optional>
#include <vector>

namespace meshgen
{

/// A quantity along the wall, by arc length.
using AlongWall = std::function<libMesh::Real(libMesh::Real)>;

/// Values at a few places on the wall, all above 0, joined in their logarithm by a smooth curve that never passes the values it
/// is between. Beyond the first and the last place they stay as they are, and the curve is level there: a slope at the nose of a
/// body that is given by its half would put a kink in every layer.
AlongWall stations(const std::vector<libMesh::Real> & places, const std::vector<libMesh::Real> & values);

/// Where the wall's nodes go: `largest` apart at most, `at_corner` at each corner, neighbours differing by `growth` at most. The
/// number of spacings between two corners is a multiple of `whole`, so that each corner is a node of every level of a family.
/// `at_tip`, when above 0: the spacing at the wall's first end, for a pointed body whose tip that is.
std::vector<libMesh::Real> wall_nodes(const Outline & wall, libMesh::Real largest, libMesh::Real at_corner, libMesh::Real growth,
                                      unsigned int whole,
                                      libMesh::Real at_tip = 0);

/// The outer boundary. One of the first two is given: it is where the field is 1.
struct Outer
{
  std::optional<Outline> curve;  ///< a curve all round the closed body
  libMesh::Real distance = 0;    ///< the closed body's offset
  libMesh::Real level = 1;       ///< the mesh ends where the field has this value, above 0
};

/// Cells near a shock.
struct ToShock
{
  Outline curve;           ///< the shock, on past the mesh's sides and outer boundary, so that its hold fades there
  libMesh::Real size;      ///< the largest cell across it
  libMesh::Real cells = 2; ///< for so many cells on each side
};

struct Request
{
  Outline wall;                     ///< closed or half; or open, and then an `extension` closes it
  libMesh::Real extension = 0;      ///< its length; its columns are not made
  std::vector<libMesh::Real> nodes{}; ///< the finest mesh's nodes: arc lengths on the wall, from 0 to its length
  Outer outer{};
  FieldSize field{};
  Tracing tracing{};

  // the layers, as they are on level `named` of the family; 0 is the coarsest
  AlongWall first{};                ///< the first cell's height
  libMesh::Real growth = 1.1;       ///< the largest ratio between neighbouring cells of a column
  unsigned int layers = 0;
  std::optional<ToShock> shock{};
  libMesh::Real neighbours = 1.11;  ///< the largest ratio between the first cells of neighbouring columns
  unsigned int named = 0;

  unsigned int levels = 1;          ///< how many meshes
  Slide slide{};                    ///< tilt 0: the columns stay on the field's lines
  AlongWall share{};                ///< each column's part of the sliding, 0 to 1; none given, all alike
};

struct Family
{
  std::vector<Grid> levels; ///< from the coarsest
  std::vector<Line> lines;  ///< the finest mesh's columns, as curves
  std::vector<libMesh::Real> lengths; ///< how much of each the mesh takes
};

Family generate(const libMesh::Parallel::Communicator & comm, const Request & request);

/// How far along a line, or straight on beyond its end, it first crosses a curve from the inside. Nothing if it does not within
/// four times `length`.
std::optional<libMesh::Real> crossing(const Line & line, libMesh::Real length, const Outline & curve);

} // namespace meshgen

#endif
