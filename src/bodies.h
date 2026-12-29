// Bodies of the plan's own making.

#ifndef MESHGEN_BODIES_H
#define MESHGEN_BODIES_H

#include "outline.h"

namespace meshgen
{

/// The upper half of a body whose outline is the outer edge of two ellipses, one on the axis of symmetry and a second raised above it, so
/// that they meet in a compression corner; then a flat. The first one's half height is 1 and its nose is the origin.
struct StackedEllipses
{
  libMesh::Real first = 2;   ///< its half length over its half height
  libMesh::Real slope = 15;  ///< the first one's slope where the corner is, degrees
  libMesh::Real turn = 30;   ///< of the wall there, degrees
  libMesh::Real second = 2;  ///< the second's half length over its half height
  libMesh::Real height = 1;  ///< its half height
  libMesh::Real flat = 0.5;  ///< from the second one's top downstream

  Complex corner() const;
  Complex centre() const; ///< of the second
  /// Its three pieces: an open wall, for the generator to close. Throws if the second wall would overhang.
  Outline wall() const;
};

} // namespace meshgen

#endif
