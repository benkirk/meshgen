// The lines of a field in space: all the columns of a surface march outward together through the shell (volume.h), each along the field.
//
// A column is traced in the shell's own coordinates: the quad of the wall over which it is, u and v from 0 to 1 in that quad, and `up`, whose whole numbers are the
// shell's layers. There the field's direction is interpolated from the eight nodes around, and no point of space has to be looked for. The coordinates have a kink where two
// quads meet, so a step ends there, on the quad's edge, and goes on in the next quad from the same place.

#ifndef MESHGEN_MARCH_H
#define MESHGEN_MARCH_H

#include "lines.h"
#include "volume.h"

#include <functional>
#include <vector>

namespace meshgen
{

/// A place in the shell.
struct Place
{
  std::size_t quad = 0;
  libMesh::Real u = 0, v = 0, up = 0; ///< (0, 0), (1, 0), (1, 1) and (0, 1) are the quad's nodes in their order
};

/// A column: a curve in space, and where each of its points is in the shell.
struct Column : Curve<libMesh::Point>
{
  std::vector<Place> places;
};

/// All the columns at one height `up`, one entry for each node of the wall: what a sideways velocity is made from.
struct Front
{
  libMesh::Real up = 0;
  std::vector<Place> places;
  std::vector<libMesh::Point> points;
  std::vector<libMesh::Point> along; ///< the field's direction, unit vectors
  std::vector<libMesh::Real> phi;
  std::vector<libMesh::Real> gone;   ///< the arc length from the wall
};

struct Marching
{
  unsigned int steps = 4; ///< from one layer of the shell to the next

  /// Sideways velocities, for columns that slide (docs/SPRINT-3d.md, L7): from where all the columns are, and the height to which the next step goes, a vector for each. A column
  /// goes along t + V, where t is the field's direction, a unit vector, and V the part square to t of what is given here; it is held for one step. None given: the field's lines.
  std::function<std::vector<libMesh::Point>(const Front & now, libMesh::Real to)> sideways{};
};

struct Marched
{
  std::vector<Column> columns; ///< one for each node of the wall, from it to the outer surface, a point at each step: as many on all, at the same heights
  std::size_t crossings = 0;   ///< how often a column went from one quad to another
};

/// March all the columns from the wall's nodes to the outer surface. Throws, saying where, if a column stops leading away from the body, or is lost at an edge.
Marched march(const ShellField & field, const Marching & how = {});

/// The point of the shell at a place.
libMesh::Point at(const Volume & shell, const Place & place);

/// The same place from the quad on the other side of its quad's edge: it must be on that edge.
Place over_edge(const std::vector<std::array<Across, 4>> & across, const Place & place, unsigned int edge);

} // namespace meshgen

#endif
