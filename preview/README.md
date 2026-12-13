# Standalone coupling interface preview

Contains only independently tested interface modules, including subcritical characteristic ports, multiport Newton algebra, static hydraulic exchange and bounded macro-step retry. Original 1D network source and native integration are not yet fully imported. This is not a validated whole-network release.

Build: `cmake -S preview -B build-preview && cmake --build build-preview && ctest --test-dir build-preview --output-on-failure`.

The original archive and the complete local development history must still be pushed from a Git-enabled client. No unrelated repository source is substituted for the supplied archive.
