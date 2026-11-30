// TP-2 DoD tests for core/topology (topology + periodic + blockset).
#include <cstdio>

#include "core/topology/blockset.hpp"
#include "core/topology/periodic.hpp"

#define RM_EXPECT(cond)                                                                        \
  do {                                                                                         \
    if (!(cond)) {                                                                             \
      std::printf("FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond);                             \
      return 1;                                                                                \
    }                                                                                          \
  } while (0)

namespace {

int testInterfaceConformalSameSize() {
  // two 4x4x4 blocks sharing the k=nk-1 face of A with k=0 face of B
  revmesh::topology::BlockSet set;
  revmesh::block::Block a(4, 4, 4, false, false, false);
  revmesh::block::Block b(4, 4, 4, false, false, false);
  const int32_t idA = set.addBlock(std::move(a));
  const int32_t idB = set.addBlock(std::move(b));
  RM_EXPECT(idA == 0 && idB == 1);

  revmesh::topology::InterfaceFace iface;
  iface.blockA = idA;
  iface.faceA = revmesh::topology::Face::kKMax;
  iface.blockB = idB;
  iface.faceB = revmesh::topology::Face::kKMin;
  set.topology().addInterface(iface);

  RM_EXPECT(set.topology().interfaceCount() == 1);
  const revmesh::topology::Status st = set.validate();
  RM_EXPECT(st == revmesh::topology::Status::kOk);
  return 0;
}

int testInterfaceMismatchedSizeFailsGracefully() {
  // block A 4x4x4, block B 5x4x4: the KMax/KMin interface tangential
  // extents (i,j) are 4x4 vs 5x4 -> node counts mismatch -> the interface
  // must fail validation with kNonConformal (not crash). A normal-direction
  // (k) size difference alone does NOT break interface conformity — the
  // shared face node count only depends on tangential extents.
  revmesh::topology::BlockSet set;
  revmesh::block::Block a(4, 4, 4, false, false, false);
  revmesh::block::Block b(5, 4, 4, false, false, false);
  const int32_t idA = set.addBlock(std::move(a));
  const int32_t idB = set.addBlock(std::move(b));

  revmesh::topology::InterfaceFace iface;
  iface.blockA = idA;
  iface.faceA = revmesh::topology::Face::kKMax;
  iface.blockB = idB;
  iface.faceB = revmesh::topology::Face::kKMin;
  set.topology().addInterface(iface);

  const revmesh::topology::Status st = set.validate();
  RM_EXPECT(st == revmesh::topology::Status::kNonConformal);
  return 0;
}

int testInterfaceMisalignedTablesFails() {
  // same sizes but inconsistent alignment table lengths -> kNotAligned
  revmesh::topology::BlockSet set;
  revmesh::block::Block a(4, 4, 4, false, false, false);
  revmesh::block::Block b(4, 4, 4, false, false, false);
  const int32_t idA = set.addBlock(std::move(a));
  const int32_t idB = set.addBlock(std::move(b));

  revmesh::topology::InterfaceFace iface;
  iface.blockA = idA;
  iface.faceA = revmesh::topology::Face::kKMax;
  iface.blockB = idB;
  iface.faceB = revmesh::topology::Face::kKMin;
  iface.flatA = {0, 1}; // deliberately not matching B side length
  iface.flatB = {0};
  set.topology().addInterface(iface);

  RM_EXPECT(set.validate() == revmesh::topology::Status::kNotAligned);
  return 0;
}

int testPeriodicPairSelfClosedValid() {
  // circumferential periodicity declared explicitly at the topology layer
  revmesh::topology::BlockSet set;
  revmesh::block::Block blk(4, 3, 8, false, false, true); // K periodic
  const int32_t id = set.addBlock(std::move(blk));

  revmesh::topology::PeriodicTopology per;
  revmesh::topology::PeriodicPair pair;
  pair.block = id;
  pair.face = revmesh::topology::Face::kKMin;
  pair.dualBlock = id;
  pair.dualFace = revmesh::topology::Face::kKMax;
  per.addPeriodicPair(pair);
  RM_EXPECT(per.size() == 1);
  RM_EXPECT(pair.selfClosed());
  RM_EXPECT(per.validate(set.grids()) == revmesh::topology::Status::kOk);

  // a self-closed pair on a non-periodic K dim must be rejected
  revmesh::block::Block nonPer(4, 3, 8, false, false, false);
  revmesh::topology::BlockSet set2;
  const int32_t id2 = set2.addBlock(std::move(nonPer));
  revmesh::topology::PeriodicTopology per2;
  revmesh::topology::PeriodicPair bad;
  bad.block = id2;
  bad.face = revmesh::topology::Face::kKMin;
  bad.dualBlock = id2;
  bad.dualFace = revmesh::topology::Face::kKMax;
  per2.addPeriodicPair(bad);
  RM_EXPECT(per2.validate(set2.grids()) ==
            revmesh::topology::Status::kInvalidArgument);
  return 0;
}

int testBlocksetGlobalNumbering() {
  revmesh::topology::BlockSet set;
  // block 0: 3x3x3 nodes = 27, cells = 2^3 = 8
  // block 1: 4x3x2 nodes = 24, cells = 3*2*1 = 6
  revmesh::block::Block b0(3, 3, 3, false, false, false);
  revmesh::block::Block b1(4, 3, 2, false, false, false);
  set.addBlock(std::move(b0));
  set.addBlock(std::move(b1));
  RM_EXPECT(set.blockCount() == 2);
  RM_EXPECT(set.totalNodeCount() == 51); // 27 + 24, interface dedup is TODO(M2)
  RM_EXPECT(set.totalCellCount() == 14); // 8 + 6
  // prefix-sum assignment: block 1 nodes start at global id 27
  RM_EXPECT(set.nodeGlobalId(0, 0) == 0);
  RM_EXPECT(set.nodeGlobalId(1, 0) == 27);
  RM_EXPECT(set.nodeGlobalId(1, 23) == 50);
  RM_EXPECT(set.cellGlobalId(0, 0) == 0);
  RM_EXPECT(set.cellGlobalId(1, 0) == 8);
  RM_EXPECT(set.cellGlobalId(1, 5) == 13);
  return 0;
}

} // namespace

int main() {
  RM_EXPECT(testInterfaceConformalSameSize() == 0);
  RM_EXPECT(testInterfaceMismatchedSizeFailsGracefully() == 0);
  RM_EXPECT(testInterfaceMisalignedTablesFails() == 0);
  RM_EXPECT(testPeriodicPairSelfClosedValid() == 0);
  RM_EXPECT(testBlocksetGlobalNumbering() == 0);
  std::printf("test_topology: all assertions passed\n");
  return 0;
}
