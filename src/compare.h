// Whether two meshes are the same: the check that a change of the code changed no mesh. Exodus files carry a time stamp, so two
// files can not be compared byte for byte.

#ifndef MESHGEN_COMPARE_H
#define MESHGEN_COMPARE_H

#include <string>
#include <vector>

namespace libMesh
{
class MeshBase;
}

namespace meshgen
{

/// How `b` differs from `a`, a line for each kind of thing that does, with how many and the first or the largest of them; empty if they
/// are the same. Nodes by the bits of their coordinates; cells by type, block and nodes in order; side sets side by side; the names
/// of blocks and side sets. All by their numbers: the same mesh numbered otherwise is another one. Node sets are not looked at, nor the
/// nodal fields a file may hold: a mesh does not carry them.
std::vector<std::string> differences(const libMesh::MeshBase & a, const libMesh::MeshBase & b);

} // namespace meshgen

#endif
