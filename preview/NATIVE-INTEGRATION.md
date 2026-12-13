# Native integration overlay

The original 314-file source archive has not yet been imported. This preview branch preserves the new coupling headers and standalone test source, plus three exact gzip patches for the original archive:

- native-baseline.patch.gz: changes to original CMake, VesselPlan, junctions, main and dependency discovery.
- native-adapter.patch.gz: new CoupledNetwork.cpp.
- native-tests.patch.gz: native network and closed-loop tests, vein test, YAML example and CI.

To reconstruct the implementation on an **unmodified original archive**, apply the three patches from an absolute path to this preview checkout; then copy include/eoncardio1d and tests/coupling_{adaptive,driver,exchange,junction,multiport,port}.cpp into the original checkout. Check patches before applying. The complete local v3 Git bundle is the preferred import path and also contains documentation and original commit history.

The seven standalone local CTests pass. Native compilation is still blocked by missing development dependencies (Eigen, yaml-cpp and FFTW); full physiological validation and performance benchmarks are not complete. The 0D bridge uses backward Euler and Junction ports; it does not yet cover the RK4 backend. Do not merge the preview as a complete network release.
