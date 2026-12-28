// The least a test needs: CHECK counts and prints what fails, run_tests() is main().

#ifndef MESHGEN_TEST_CHECK_H
#define MESHGEN_TEST_CHECK_H

#include "libmesh/libmesh.h"

#include <algorithm>
#include <exception>
#include <functional>
#include <iostream>
#include <string>
#include <utility>
#include <vector>

inline int checks = 0, failures = 0;

#define CHECK(what)                                                                                                    \
  do                                                                                                                   \
    {                                                                                                                  \
      ++checks;                                                                                                        \
      if (!(what))                                                                                                     \
        ++failures, std::cout << "  FAILED " << __FILE__ << ":" << __LINE__ << ": " << #what << std::endl;             \
    }                                                                                                                  \
  while (false)

/// Whether f() throws a std::exception whose message holds `part`.
template <class F>
bool refuses(const F & f, const std::string & part)
{
  try
    {
      f();
    }
  catch (const std::exception & e)
    {
      return std::string(e.what()).find(part) != std::string::npos;
    }
  return false;
}

using Test = std::pair<const char *, std::function<void(const libMesh::Parallel::Communicator &)>>;

/// All the tests, or those named on the command line.
inline int run_tests(int argc, char ** argv, const std::vector<Test> & tests)
{
  libMesh::LibMeshInit init(argc, argv);
  const std::vector<std::string> only(argv + 1, argv + argc);
  for (const auto & [name, test] : tests)
    {
      if (!only.empty() && std::find(only.begin(), only.end(), name) == only.end())
        continue;
      std::cout << name << std::endl;
      try
        {
          test(init.comm());
        }
      catch (const std::exception & e)
        {
          ++failures, std::cout << "  FAILED: threw: " << e.what() << std::endl;
        }
    }
  std::cout << checks << " checks, " << failures << " failed" << std::endl;
  return failures || !checks ? 1 : 0;
}

#endif
