# Standalone coupling interface preview

Contains independently tested characteristic ports, multiport Newton algebra, static hydraulic exchange, bounded macro-step retry, and the same generic closed-loop driver used by the backward-Euler Cardio0D bridge. The driver test uses analytical synthetic adapter models, not a native physiological network. The original 1D network source and native integration are not yet fully imported. This is not a validated whole-network release.

Build: `cmake -S preview -B build-preview && cmake --build build-preview && ctest --test-dir build-preview --output-on-failure`.

The original archive and complete local development history must still be pushed from a Git-enabled client. No unrelated repository source is substituted for the supplied archive.
