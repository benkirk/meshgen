// The least a test needs: CHECK counts and prints what fails, run_tests() is main().

#ifndef MESHGEN_TEST_CHECK_H
#define MESHGEN_TEST_CHECK_H

#include "field.h"

#include "libmesh/libmesh.h"
#include "libmesh/parallel.h"

#include <algorithm>
#include <cstdio>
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
        ++failures, std::fflush(stdout),                                                                               \
            std::cerr << "  FAILED " << __FILE__ << ":" << __LINE__ << ": " << #what << std::endl;                     \
    }                                                                                                                  \
  while (false)

/// How a test solves on these ranks: the direct solver is for one only.
inline meshgen::Solver solver_for(const libMesh::Parallel::Communicator & comm) { return comm.size() > 1 ? meshgen::Solver::multigrid : meshgen::Solver::direct; }

/// Whether every rank has the same numbers, to the bit. All ranks call it.
inline bool same_everywhere(const libMesh::Parallel::Communicator & comm, const std::vector<libMesh::Real> & mine)
{
  auto first = mine;
  comm.broadcast(first);
  bool same = first == mine;
  comm.min(same);
  return same;
}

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

/// All the tests, or those named on the command line. On several ranks the first one prints, a check that fails is told by the rank where it does, and one failure fails them all.
inline int run_tests(int argc, char ** argv, const std::vector<Test> & tests)
{
  libMesh::LibMeshInit init(argc, argv);
  if (init.comm().rank() && !std::freopen("/dev/null", "w", stdout))
    return 1;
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
          ++failures, std::fflush(stdout), std::cerr << "  FAILED: threw: " << e.what() << std::endl;
        }
    }
  init.comm().sum(failures);
  std::cout << checks << " checks, " << failures << " failed" << std::endl;
  return failures || !checks ? 1 : 0;
}

#endif
