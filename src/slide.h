// Columns that leave the field's lines by sliding along its levels, at a rate set by the tilt they may have.
//
// In the field's own coordinates, phi up the lines and psi, its conjugate function, along the levels, angles are kept. So a column
// psi(phi) is tilted from the lines by atan(d psi / d phi), whatever the shape. The columns between two that are held relax toward
// even spacing on each level, all at one relative rate, so that they cannot cross: the fastest that keeps every tilt under the cap.
// The wall's nodes do not move. python/meshgen/slide.py is the same rule, tried there first; for the plane only.

#ifndef MESHGEN_SLIDE_H
#define MESHGEN_SLIDE_H

#include "lines.h"

#include <vector>

namespace meshgen
{

struct Slide
{
  libMesh::Real tilt = 0;  ///< the largest angle between a column and the line it crosses, degrees; 0: no sliding
  libMesh::Real start = 0; ///< the distance from the wall over which the tilt is let in, above 0
  libMesh::Real ratio = 1; ///< the widest gap over the narrowest on a level at which sliding ends, 1 or more
  libMesh::Real band = 4;  ///< it slows down from so many times that ratio
};

/// The columns between lines.front() and lines.back(), which are held; the others start on their lines. `psi`: the conjugate
/// function on each line, increasing, to the field's scale. `share`: how much of the motion each takes, 0 to 1, or empty for all.
/// The columns end where the field is `level`. Slide the finest of a family of meshes and take every second column for the next:
/// meshes slid apart do not share columns.
std::vector<Line> slide(const std::vector<const Line *> & lines, const std::vector<libMesh::Real> & psi, libMesh::Real level,
                        const Slide & how, const std::vector<libMesh::Real> & share = {});

} // namespace meshgen

#endif
