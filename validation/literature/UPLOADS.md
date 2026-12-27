# Source intake for LITVAL-01–16

## Priority A — blocking published reproduction
- Boileau et al. 2015, doi:10.1002/cnm.2732. Obtain the complete original ZIP from https://doi.org/10.6084/m9.figshare.1586944 (CC0; download-all is about 30 MB) or the Wiley supplementary ZIP cnm2732-sup-0001-Supplementary.zip. Preserve original archive bytes, filenames, provenance, geometry, inlet traces and reference P/Q/A outputs. One archive covers the six benchmark cases (LITVAL-02–07). No extra Matthys or ADAN uploads are needed until its contents are mapped.
- Mynard & Smolich 2015, doi:10.1007/s10439-015-1313-8, author accepted manuscript https://hdl.handle.net/11343/58855, and erratum doi:10.1007/s10439-016-1564-z. The author manuscript and [Figure 4 extraction](networks/mynard-figure4.json) are available. The [396-vessel pipeline](networks/MYNARD396.md) requires both original `10439_2015_1313_MOESM{1,2}_ESM.xlsx` files for a repeat run. Original solver inputs, initial states and numerical traces would still improve reproducibility.

## Priority B
- [Reymond 2009](https://doi.org/10.1152/ajpheart.00037.2009). The [local study](reymond.md) cross-checks the journal and the EPFL thesis. Missing originals include the unrounded and reflection-adjusted geometry, actual R1/R2 split, tabulated ventricular elastance and coronary response, waveforms and probe coordinates, and the authors' harmonic and wall-history implementation.
- [Kroon 2012](https://pmc.ncbi.nlm.nih.gov/articles/PMC3361674/). The [local study](kroon.md) uses [Mulder chapter 5](https://doi.org/10.6100/IR721569) for connectivity, the 60 geometries, 24 WK3 loads and density. Still needed for independent replication are the numerical root and reference traces, site positions and clarification of the area constant at startup.

## Optional, after inspecting Boileau
- Matthys et al. 2007, doi:10.1016/j.jbiomech.2007.05.027; additional raw 37-branch experimental traces if absent in benchmark.
- Blanco et al. 2015, doi:10.1109/TBME.2014.2364522, original detailed ADAN model/parameter files if extending beyond the reduced benchmark; not interchangeable with the Boileau network or the current 77-segment repository case.
- LITVAL-15 has [Fossan baseline and disease comparisons](fossan.md). Original prescribed inlet files, coarctation placement and disease-state time series would allow independent waveform verification beyond the published figures.

## Offline intake
Run `python3 validation/literature/inspect_upload.py source.zip intake.json`. The script inventories ZIP and one nested ZIP level, checks CRC through reading, records SHA256, rejects unsafe paths, duplicate names, encryption and oversized members, and does not extract or execute entries. It deliberately reports publisher_verified=false. Compare exact bytes with trusted publisher metadata before constructing the existing author-comparator manifest. Do not commit non-redistributable source files to the public repository. The online fetch workflow remains the preferred path when it succeeds.

## Independent verification added
- LITVAL-02: spatial_metrics.py integrates piecewise-linear error on a predeclared physical interval without extrapolation or fitted spatial shifts; use for Boileau fixed-time profiles after source mapping.
- LITVAL-11 retains the independent Python wall reference and a native pressure-flow solver. [The 82 local runs](kroon.md) compare two figure-derived inflows without adjusting model parameters. The results do not certify agreement with the author data.
- Local execution: test_inspect_upload (3/3), test_spatial_metrics (4/4), test_kroon_reference (3/3). These 10 tests validate infrastructure and constitutive equations, not original full-network trajectories. CI and author-data comparison are still required. No previously accepted native trajectory was recomputed.
