// A case for the jobs that make meshes by a file: the flare's and the double cone's. A stream is data, not code (docs/PLAN.md, decision 27).

#ifndef MESHGEN_CASE_FILE_H
#define MESHGEN_CASE_FILE_H

#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace meshgen
{

/// Lines of a name and numbers; a name may come again, and its rows are kept in order. # starts a comment.
struct Case
{
  std::map<std::string, std::vector<std::vector<double>>> rows;
  explicit Case(const std::string & name)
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
  const std::vector<std::vector<double>> & any(const std::string & key) const
  {
    const auto found = rows.find(key);
    if (found == rows.end())
      throw std::runtime_error("the case file has no " + key);
    return found->second;
  }
  const std::vector<std::vector<double>> & all(const std::string & key, std::size_t width) const
  {
    const auto & found = any(key);
    for (const auto & r : found)
      if (r.size() != width)
        throw std::runtime_error("the case file's " + key + " takes " + std::to_string(width) + " numbers");
    return found;
  }
  double one(const std::string & key) const { return all(key, 1)[0][0]; }
  double one(const std::string & key, double otherwise) const { return rows.count(key) ? one(key) : otherwise; }
};

} // namespace meshgen

#endif
