// Two other ways to run columns from a wall to the surface around it, to set beside the field's lines. For the plane. Hand what they
// return to the generator as Request::given: it then lays the same layers on them, and only the lines differ.
//
// Both go from an open wall that starts on y = 0 to the surface around the body it is closed into. Their last column ends where the
// wall's last normal meets that surface.

#ifndef MESHGEN_COMPETITORS_H
#define MESHGEN_COMPETITORS_H

#include "lines.h"
#include "outline.h"

#include <vector>

namespace meshgen
{

/// Straight lines. The wall's ends and corners are matched with places on the surface around it, a corner with the place where the
/// line that halves its angle comes out; between two of them a node's part of the arc length is the same on both.
std::vector<Line> straight_lines(const Outline & wall, const Outline & around, const std::vector<libMesh::Real> & nodes);

/// Normals, smoothed layer by layer. A front starts as the wall and moves out in many steps, each node along the front's own normal
/// evened out along the front over `reach` times the height reached, and by such a part of the way left that all arrive together.
std::vector<Line> smoothed_normals(const Outline & wall, const Outline & around, const std::vector<libMesh::Real> & nodes, libMesh::Real reach);

} // namespace meshgen

#endif
