# Standalone interface preview (COUPLE1D-07)

This branch contains only the locally tested multiport algebra module and its independent synthetic test. The original 1D solver, transactional integration and 0D bridge are NOT imported here. It is not a production solver release and does not establish native network validation.

Build: `cmake -S preview -B build-preview && cmake --build build-preview && ctest --test-dir build-preview --output-on-failure`.

Full project import remains pending because the local archive cannot be sent as a binary through the available repository connection. The local delivery includes a Git bundle preserving the original baseline and all work in progress.
