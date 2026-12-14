# JUNCTION-05b/c: stateful junction transaction groundwork

The existing native stenosis node updates NetNode::Qold at each successful
substep. A vessel-only rollback is insufficient for a future stateful
CoupledNetwork. This increment captures only STENOSIS node flow histories
along with the vessel snapshot, restores them on rejected/replaced trials,
copies them when cloning accepted state, and serializes them for restart.
Stateless nodes' uninitialized Qold fields are never read.

JunctionHistory uses one-based node IDs in immutable topology order.
Restore validates all stateful IDs before writing and is allocation-free
and noexcept. A mismatch during internal rollback is an invariant failure.
Checkpoint parsing is against the trusted destination topology, not a
count-controlled allocation. It rejects missing, duplicated, reordered,
nonfinite or truncated histories. The full checkpoint loader additionally
rejects a history inconsistent with the upstream accepted face flow
(or nonzero history at step zero) and trailing data, before swapping
the candidate into the live network.

Stateless networks still emit the original EON1D 1 format without any
history section. The reserved EON1D 2 format appends STENOSIS records only
for a stateful topology. Full native regression tests now check that
stateless networks reject v2 and unexpected history tails atomically.

## Qualification and scope

The local dependency-free C++20 test passed with g++ -O2 -Wall -Wextra
-Wpedantic -fno-fast-math, and separately with AddressSanitizer and
UndefinedBehaviorSanitizer. It covers three stateful nodes, stateless
sentinels, rollback, accepted-state cloning, bitwise restart including
negative zero, topology mismatch without partial writes, eleven malformed
serialized sections, nonfinite live history, and version-1 compatibility.

Tested Git blobs:
- JunctionHistory.hpp: b3084ef7ff3acb2eba598a3eeda448b7cf40b6e2
- coupling_junction_history.cpp: d9a7c0e69890626ecfd04ba2103cca446a30c6ce

Run the standalone test with:
    g++ -std=c++20 -O2 -fno-fast-math -Iinclude tests/coupling_junction_history.cpp -o /tmp/junction-history
    /tmp/junction-history

Full-library CTest and integration of the snapshot hooks remain pending CI.
The local container has no GitHub DNS access, yaml-cpp or FFTW development
packages. No native stateful-network trajectory was executed here.

This is groundwork, NOT qualification of coupled stenosis: the existing
configuration refusal remains. A second explicit LTS refusal protects the
future stateful path. The existing common-head junction audit and conservative
refinement do not yet model a pressure drop. The next increment must integrate
the corrected loss law, a history-aware total-head audit and native transient
rollback/restart tests, after the pending stenosis model PRs are qualified.
No new constitutive or time-integration equations are introduced here.
