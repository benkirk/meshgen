// hypre's algebraic multigrid as the solves share it (field.C, nonlinear.C). Internal to src/.

#ifndef MESHGEN_MULTIGRID_H
#define MESHGEN_MULTIGRID_H

#include "libmesh/petsc_solver_exception.h"

#include <petscksp.h>

#include <string>
#include <utility>
#include <vector>

namespace meshgen
{

/// Give `pc`, which is hypre's BoomerAMG by its type or becomes it, the settings chosen in experiments/eikonal/REPORT.md. PETSc takes them as options only: they go into a list of their own, read
/// here and dropped, so that no later solve sees them. The command line is read when the system is solved, after this. `prefix`: of the solver's options.
/// `transport`: the equation is mostly transport where e is small against the cells, which the usual smoothers do not take: an incomplete factorisation smooths the two finest levels instead.
inline void set_up_multigrid(const libMesh::Parallel::Communicator & comm, PC pc, const std::string & prefix = "", bool transport = false)
{
  using libMesh::libmesh_ignore; // LibmeshPetscCall2 needs it
  PetscOptions own;
  LibmeshPetscCall2(comm, PetscOptionsCreate(&own));
  std::vector<std::pair<std::string, const char *>> settings{{"coarsen_type", "HMIS"}, {"interp_type", "ext+i"}, {"P_max", "4"}, {"strong_threshold", "0.5"}};
  if (transport)
    settings.insert(settings.end(), {{"smooth_type", "Euclid"}, {"smooth_num_levels", "2"}});
  for (const auto & [name, value] : settings)
    LibmeshPetscCall2(comm, PetscOptionsSetValue(own, ("-" + prefix + "pc_hypre_boomeramg_" + name).c_str(), value));
  LibmeshPetscCall2(comm, PetscOptionsPush(own));
  LibmeshPetscCall2(comm, PCSetFromOptions(pc));
  LibmeshPetscCall2(comm, PetscOptionsPop());
  LibmeshPetscCall2(comm, PetscOptionsDestroy(&own));
}

} // namespace meshgen

#endif
