# Source intake for LITVAL-01–16

## Priority A — blocking published reproduction
- Boileau et al. 2015, doi:10.1002/cnm.2732. Obtain the complete original ZIP from https://doi.org/10.6084/m9.figshare.1586944 (CC0; download-all is about 30 MB) or the Wiley supplementary ZIP cnm2732-sup-0001-Supplementary.zip. Preserve original archive bytes, filenames, provenance, geometry, inlet traces and reference P/Q/A outputs. One archive covers the six benchmark cases (LITVAL-02–07). No extra Matthys or ADAN uploads are needed until its contents are mapped.
- Mynard & Smolich 2015, doi:10.1007/s10439-015-1313-8, author accepted manuscript https://hdl.handle.net/11343/58855, and erratum doi:10.1007/s10439-016-1564-z. Request all available parameter tables and author electronic supplement/model inputs, especially arterial/venous/pulmonary/coronary/cerebral/portal topology, bed parameters, initial states, and reference traces. Existing reduced 0D example is not original anatomy.

## Priority B
- Reymond et al. 2009, doi:10.1152/ajpheart.00037.2009. Public full text is available at the journal. Obtain any full network input and parameter tables/appendices, measured or computed reference pressure and flow series; Witzig-Womersley friction and nonlinear viscoelastic wall must be matched.
- Kroon et al. 2012, doi:10.1155/2012/156094, full text https://pmc.ncbi.nlm.nih.gov/articles/PMC3361674/ (no PDF required to begin). Critical dependency: Mulder et al. 2011, doi:10.1016/j.medengphy.2010.09.021, Tables 2–3, geometry and Windkessel parameters. Kroon also requires the original inlet trace and reference site coordinates. Kroon text reports density 1.05 kg/m3 in section 2.4.1; flag the apparent unit inconsistency for author/parameter cross-check rather than silently treating it as a verified density.

## Optional, after inspecting Boileau
- Matthys et al. 2007, doi:10.1016/j.jbiomech.2007.05.027; additional raw 37-branch experimental traces if absent in benchmark.
- Blanco et al. 2015, doi:10.1109/TBME.2014.2364522, original detailed ADAN model/parameter files if extending beyond the reduced benchmark; not interchangeable with the Boileau network or the current 77-segment repository case.
- LITVAL-15: a pathological benchmark requires a paper with original healthy/pathological inputs and independent observations. A 25% synthetic perturbation is not a reproduced disease.

## Offline intake
Run `python3 validation/literature/inspect_upload.py source.zip intake.json`. The script inventories ZIP and one nested ZIP level, checks CRC through reading, records SHA256, rejects unsafe paths, duplicate names, encryption and oversized members, and does not extract or execute entries. It deliberately reports publisher_verified=false. Compare exact bytes with trusted publisher metadata before constructing the existing author-comparator manifest. Do not commit non-redistributable source files to the public repository. The online fetch workflow remains the preferred path when it succeeds.

## Independent verification added
- LITVAL-02: spatial_metrics.py integrates piecewise-linear error on a predeclared physical interval without extrapolation or fitted spatial shifts; use for Boileau fixed-time profiles after source mapping.
- LITVAL-11: kroon_reference.py integrates the published Eq. 5 pressure-dependent compliance analytically, checks the inverse on the positive-area branch, and implements the Eq. 3–4 profile coefficients and shear. It is an independent constitutive reference only, not a native finite-volume implementation. The intrinsic wave-speed diagnostic excludes shear-gradient and advection effects. A test density of 1060 kg/m3 is synthetic, not a correction of the paper's value.
- Local execution: test_inspect_upload (3/3), test_spatial_metrics (4/4), test_kroon_reference (3/3). These 10 tests validate infrastructure and constitutive equations, not original full-network trajectories. CI and author-data comparison are still required. No previously accepted native trajectory was recomputed.
