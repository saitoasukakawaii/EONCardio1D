cmake_minimum_required(VERSION 3.16)
project(EONStenosisEquivalence LANGUAGES CXX)
# Separate native source allows testing the candidate before both dependency
# branches are merged. After integration, default to the current checkout.
get_filename_component(CANDIDATE_ROOT "../.." ABSOLUTE BASE_DIR "${CMAKE_CURRENT_SOURCE_DIR}")
set(EON_STENOSIS_NATIVE_ROOT "${CANDIDATE_ROOT}" CACHE PATH "Corrected native Cardio1D source")
set(HREATS_BUILD_TESTS OFF CACHE BOOL "" FORCE)
set(HREATS_NATIVE OFF CACHE BOOL "" FORCE)
set(HREATS_STRICT_FP ON CACHE BOOL "" FORCE)
set(USE_OpenMP OFF CACHE BOOL "" FORCE)
set(USE_TRANSPORT OFF CACHE BOOL "" FORCE)
set(USE_ADIOS2 OFF CACHE BOOL "" FORCE)
set(EONCARDIO1D_ALLOW_FETCH_DEPS OFF CACHE BOOL "" FORCE)
add_subdirectory("${EON_STENOSIS_NATIVE_ROOT}" cardio1d EXCLUDE_FROM_ALL)
# Use one copy of Port.hpp (the native checkout's); avoid duplicate class
# definitions when the candidate and native source live in separate trees.
configure_file("${CANDIDATE_ROOT}/include/eoncardio1d/StenosisCoupling.hpp"
               "${CMAKE_CURRENT_BINARY_DIR}/generated/StenosisCoupling.hpp" COPYONLY)
add_executable(stenosis-equivalence compare.cpp)
target_compile_features(stenosis-equivalence PRIVATE cxx_std_20)
target_link_libraries(stenosis-equivalence PRIVATE EON::Cardio1D)
target_include_directories(stenosis-equivalence PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/generated" "${EON_STENOSIS_NATIVE_ROOT}/include/eoncardio1d")
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(stenosis-equivalence PRIVATE -fno-fast-math -ffp-contract=off)
endif()
