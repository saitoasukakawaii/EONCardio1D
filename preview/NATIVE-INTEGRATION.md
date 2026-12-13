# Native baseline integration patch

`native-baseline.patch.gz` contains the exact changes to existing files in the original supplied 1D archive (ArteryNode, VesselPlan, main, CMake and dependency discovery). It is not the full solver or the complete overlay. The full local v3 Git bundle includes the new native adapter, all tests and original data.

Apply only to the original source baseline, in a clean checkout:
```sh
gzip -dc native-baseline.patch.gz | git apply --check
gzip -dc native-baseline.patch.gz | git apply
```

This patch is not sufficient by itself: it requires the newly added adapter, headers and tests. Native build and integration validation remain blocked pending the complete import and dependencies. Do not merge the preview branch as a whole-network release.
