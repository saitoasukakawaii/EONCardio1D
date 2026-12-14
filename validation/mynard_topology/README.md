# LITVAL-14: source-bound topology review

This increment is a follow-on to PR #19, not a native simulation and not a reproduction of the full Mynard & Smolich 2015 circulation (doi:10.1007/s10439-015-1313-8). It does not modify production kernels, change author source bytes, or start another long validation matrix. Original supplements remain external inputs.

Run from the repository root:

    python3 validation/literature/inspect_mynard.py 10439_2015_1313_MOESM1_ESM.xlsx 10439_2015_1313_MOESM2_ESM.xlsx inventory.json
    python3 validation/mynard_topology/resolve_mynard_topology.py inventory.json topology-audit.json
    cd validation/mynard_topology
    python3 -m unittest -v test_resolve_mynard_topology

Six explicitly reviewed alias candidates are allowed only when an opposite endpoint declares the original segment. The original token, candidate, identity and reciprocal worksheet row are recorded. The 397 reciprocal directed segment relations include two with explicit valve markers: LVot–AoRt and RVot–MPA. They are excluded from direct endpoint union. The resulting 187 partial junction groups are on the 396-row graph, not a full 436-instance network.

There are 14 reciprocally supported alias corrections out of the 19 previously unresolved tokens. Five remain: Intercostals, RThigh, LThigh, vRRetroManA, vLRetroManA. Two further segment edges have only one-sided source declarations. Thirty-three exact unprefixed venous bed-name references are recorded separately for review, not treated as explicit VB declarations. Eight coronary bed instances are paired by exact instance labels to three-layer template parameter rows; neither allocation nor dynamic microvascular physics is assumed. All original multiplicities, valve interfaces and the unindexed hepatic parameter require explicit treatment in the eventual model.

See local-receipt.json for the audited source hashes and measured counts. The source workbook content and full derived graph are not redistributed. The JSON output always says runnable=false; no numerical or clinical qualification is claimed. The standalone unit tests cover reciprocal alias evidence, rejection of unsupported alias, unprefixed beds, valve separation, one-sided edges, coronary allocation and duplicate identity.
