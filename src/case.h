// A case for the jobs that make meshes by a file. A stream is data, not code (docs/PLAN.md, decision 27): what a case gives is read
// from its file, and what more than one job asks of it is asked here. Lengths in a file are in mm, but first cells are in um.

#ifndef MESHGEN_CASE_H
#define MESHGEN_CASE_H

#include "generator.h"

#include "libmesh/id_types.h"

#include <array>
#include <functional>
#include <map>
#include <string>
#include <vector>

namespace meshgen
{

/// Lines of a name and numbers; a name may come again, and its rows are kept in order. # starts a comment.
struct Case
{
  std::map<std::string, std::vector<std::vector<double>>> rows;

  /// Throws std::runtime_error if there is no such file; what is asked of a case below throws it, naming the key, if the file has not got it.
  explicit Case(const std::string & file);

  bool has(const std::string & key) const { return rows.count(key) > 0; }
  /// The rows of a name, of whatever width
  const std::vector<std::vector<double>> & any(const std::string & key) const;
  /// The same, each of `width` numbers
  const std::vector<std::vector<double>> & all(const std::string & key, std::size_t width) const;
  /// The rows of a name as points, x and y
  std::vector<Complex> points(const std::string & key) const;
  double one(const std::string & key) const { return all(key, 1)[0][0]; }
  double one(const std::string & key, double otherwise) const { return has(key) ? one(key) : otherwise; }

  /// `sides`: the solver's numbers for four side sets, in the order that the job says
  std::array<libMesh::boundary_id_type, 4> sides() const;

  struct Stream
  {
    double mach;
    Complex way;       ///< its direction, of length 1
    double mach_angle; ///< in degrees
  };
  /// `stream`: the Mach number, and the degrees up from x
  Stream stream() const;

  /// `first`, a row each: a distance along the wall from its nose or tip, below 0 on the other side of it, and the height of the first cell
  /// there, in um. Returns the heights in mm by the place on the wall, whose nose or tip is at `nose`.
  AlongWall first_cells(double nose) const;

  /// `separation` and `reattachment`, any number of rows each: x, the spacing along the wall on level 0, and for how far to each side.
  /// `along` gives the place on the wall at an x, and the finest level's spacings are `finer` times smaller. With `needed`, a case
  /// without one of the two is refused.
  std::vector<WallSize> separated(const std::function<double(double)> & along, unsigned int finer, bool needed) const;
};

} // namespace meshgen

#endif
