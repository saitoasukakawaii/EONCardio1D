# Coupling reference build

Build dependency-free coupling tests with `cmake -S preview -B build-preview`. To compile and test the actual EONCardio0D numerical kernel without its YAML/JSON parser, add `-DEONCARDIO0D_SOURCE_DIR=/path/to/checkout` using upstream commit `01d285332ca03dda19558f3aeb7b230e3ce13f57`. See [v4 qualification](../docs/coupling-v4.md) for evidence and limitations.
