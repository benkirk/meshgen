#include "case.h"

#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>

namespace meshgen
{

Case::Case(const std::string & name)
{
  std::ifstream file(name);
  if (!file)
    throw std::runtime_error("no case file " + name);
  for (std::string text; std::getline(file, text);)
    {
      std::istringstream in(text.substr(0, text.find('#')));
      std::string key;
      if (!(in >> key))
        continue;
      std::vector<double> row;
      for (double v; in >> v;)
        row.push_back(v);
      rows[key].push_back(row);
    }
}

const std::vector<std::vector<double>> & Case::any(const std::string & key) const
{
  const auto found = rows.find(key);
  if (found == rows.end())
    throw std::runtime_error("the case file has no " + key);
  return found->second;
}

const std::vector<std::vector<double>> & Case::all(const std::string & key, std::size_t width) const
{
  const auto & found = any(key);
  for (const auto & r : found)
    if (r.size() != width)
      throw std::runtime_error("the case file's " + key + " takes " + std::to_string(width) + " numbers");
  return found;
}

std::vector<Complex> Case::points(const std::string & key) const
{
  std::vector<Complex> z;
  for (const auto & row : all(key, 2))
    z.push_back({row[0], row[1]});
  return z;
}

std::array<libMesh::boundary_id_type, 4> Case::sides() const
{
  const auto & given = all("sides", 4)[0];
  std::array<libMesh::boundary_id_type, 4> ids;
  for (std::size_t k = 0; k < ids.size(); ++k)
    ids[k] = static_cast<libMesh::boundary_id_type>(given[k]);
  return ids;
}

Case::Stream Case::stream() const
{
  const double degree = std::acos(-1.) / 180;
  const auto & given = all("stream", 2)[0];
  return {given[0], std::polar(1., given[1] * degree), std::asin(1 / given[0]) / degree};
}

AlongWall Case::first_cells(double nose) const
{
  std::vector<double> places, heights;
  for (const auto & row : all("first", 2))
    places.push_back(nose + row[0]), heights.push_back(row[1] * 1e-3);
  return stations(places, heights);
}

std::vector<WallSize> Case::separated(const std::function<double(double)> & along, unsigned int finer, bool needed) const
{
  std::vector<WallSize> sizes;
  for (const char * key : {"separation", "reattachment"})
    if (needed || has(key))
      for (const auto & row : all(key, 3))
        sizes.push_back({along(row[0]), row[1] / finer, row[2]});
  return sizes;
}

} // namespace meshgen
