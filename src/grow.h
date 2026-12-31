// Volumes of HEX8 grown from a surface of quads along the lines of a field: one field, one set of lines, every level of the family a sample of it.
//
// The order of the work is that of the plane's generator (generator.h): first the columns, as curves; then the layers, by arc length on them.

#ifndef MESHGEN_GROW_H
#define MESHGEN_GROW_H

#include "march.h"
#include "volume.h"

#include "libmesh/parallel.h"

#include <functional>
#include <vector>

namespace meshgen
{

struct GrowRequest
{
  using Real = libMesh::Real;

  std::vector<Surface> walls; ///< the wall on each level, from the coarsest: a coarser one's nodes are the finer one's first (surface.h). As many levels as walls
  const Shape & body;         ///< what their nodes lie on
  const Shape & outer;        ///< where the volume ends; around the body, and convex as it is
  ShellLayers shell{};        ///< of the shell on which the field is solved, over the finest wall; `number` 0: as many as the finest level has
  Marching marching{};

  // the layers, as they are on level `named` of the family; 0 is the coarsest
  std::function<Real(const libMesh::Point &)> first{}; ///< the first cell's height at a node of the wall
  Real growth = 1.1;                                   ///< the largest ratio between neighbouring cells of a column
  unsigned int layers = 0;
  Real neighbours = 1.11; ///< the largest ratio between the first cells of neighbouring columns
  unsigned int named = 0;
};

struct Grown
{
  std::vector<Volume> levels;  ///< from the coarsest: a coarser level's nodes are the finer one's, to the bit
  std::vector<Column> columns; ///< the finest level's, as curves, each ending on the outer surface
  std::size_t crossings = 0;   ///< Marched::crossings
};

/// Solve the field, march the columns and lay the layers. Throws for a wall that is not closed, does not face outward, is off its body or is not nested; where the march does; and where
/// a column has no room for its layers, or needs more. It does not look the volumes over: that is look_over() of faults.h, on each level's mesh.
Grown grow(const libMesh::Parallel::Communicator & comm, const GrowRequest & request);

/// The same on columns that are given, one for each node of the finest wall.
Grown lay(const GrowRequest & request, std::vector<Column> columns);

/// Columns that are straight, along the body's normals: what the field's lines are compared with.
std::vector<Column> straight(const GrowRequest & request);

/// How even a surface's quads are.
struct Evenness
{
  libMesh::Real variation = 0;  ///< of the areas: the standard deviation over the mean
  libMesh::Real extremes = 1;   ///< the largest area over the smallest
  libMesh::Real neighbours = 1; ///< the worst ratio of two quads that touch along an edge
};
Evenness evenness(const Surface & surface);

struct VolumeMeasures
{
  libMesh::Real skew = 0, skew_rms = 0;             ///< between a column and the normal of its layer at a corner of a quad, looking down from the layer, in degrees
  libMesh::Real outer_skew = 0, outer_skew_rms = 0; ///< the same on the outer surface alone
  libMesh::Real growth = 1;                         ///< the largest ratio, either way, between neighbouring cells on a column
};
VolumeMeasures measure(const Volume & volume);

} // namespace meshgen

#endif
