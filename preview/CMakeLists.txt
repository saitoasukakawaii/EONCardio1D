cmake_minimum_required(VERSION 3.16)
project(EONCardio1DInterfacePreview LANGUAGES CXX)
enable_testing()
foreach(kind multiport exchange port adaptive driver junction vein junction_root)
  add_executable(coupling-${kind}-check ../tests/coupling_${kind}.cpp)
  target_compile_features(coupling-${kind}-check PRIVATE cxx_std_20)
  target_include_directories(coupling-${kind}-check PRIVATE ../include)
  if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(coupling-${kind}-check PRIVATE -fno-fast-math)
  endif()
  add_test(NAME coupling-${kind} COMMAND coupling-${kind}-check)
endforeach()
# The native 0D numerical kernel needs neither YAML nor JSON parsing for this
# programmatically constructed reference network. Use the exact upstream files.
set(EONCARDIO0D_SOURCE_DIR "" CACHE PATH "Pinned EONCardio0D source checkout")
if(EONCARDIO0D_SOURCE_DIR)
  add_library(cardio0d-numeric STATIC
    "${EONCARDIO0D_SOURCE_DIR}/src/network.cpp"
    "${EONCARDIO0D_SOURCE_DIR}/src/rk4.cpp"
    "${EONCARDIO0D_SOURCE_DIR}/src/mynard.cpp"
    "${EONCARDIO0D_SOURCE_DIR}/src/coronary.cpp")
  target_include_directories(cardio0d-numeric PUBLIC "${EONCARDIO0D_SOURCE_DIR}/include")
  target_compile_features(cardio0d-numeric PUBLIC cxx_std_17)
  add_executable(coupling-cardio0d-bridge-check ../tests/coupling_cardio0d_bridge.cpp)
  target_compile_features(coupling-cardio0d-bridge-check PRIVATE cxx_std_20)
  target_include_directories(coupling-cardio0d-bridge-check PRIVATE ../include)
  target_link_libraries(coupling-cardio0d-bridge-check PRIVATE cardio0d-numeric)
  add_test(NAME coupling-cardio0d-bridge COMMAND coupling-cardio0d-bridge-check)
endif()
