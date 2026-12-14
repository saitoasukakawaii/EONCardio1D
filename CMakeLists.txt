cmake_minimum_required(VERSION 3.16)
project(HREATS-TFBLAB VERSION 0.1.0 LANGUAGES CXX)

# Standalone characteristic tests are useful without YAML, Eigen or Fortran.
option(EONCARDIO1D_ALLOW_FETCH_DEPS "Allow fetching missing yaml-cpp" ON)
option(EONCARDIO1D_PORT_TESTS_ONLY "Only build dependency-free coupling port tests" OFF)
function(eon_add_port_tests)
    foreach(kind port vein multiport exchange adaptive driver junction cycle krylov valve terminal local_time junction_root stenosis_geometry)
        add_executable(coupling-${kind}-check tests/coupling_${kind}.cpp)
        target_compile_features(coupling-${kind}-check PRIVATE cxx_std_20)
        target_include_directories(coupling-${kind}-check PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)
        if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
            target_compile_options(coupling-${kind}-check PRIVATE -fno-fast-math)
        endif()
        add_test(NAME coupling-${kind} COMMAND coupling-${kind}-check)
    endforeach()
    # Separate target avoids changing the existing port-test list.
    add_executable(coupling-junction-history-check tests/coupling_junction_history.cpp)
    target_compile_features(coupling-junction-history-check PRIVATE cxx_std_20)
    target_include_directories(coupling-junction-history-check PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(coupling-junction-history-check PRIVATE -fno-fast-math)
    endif()
    add_test(NAME coupling-junction-history COMMAND coupling-junction-history-check)
    add_executable(coupling-stenosis-characteristic-check tests/coupling_stenosis_characteristic.cpp)
    target_compile_features(coupling-stenosis-characteristic-check PRIVATE cxx_std_20)
    target_include_directories(coupling-stenosis-characteristic-check PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(coupling-stenosis-characteristic-check PRIVATE -fno-fast-math -ffp-contract=off)
    endif()
    add_test(NAME coupling-stenosis-characteristic COMMAND coupling-stenosis-characteristic-check)
    add_executable(spatial-tangent-check tests/spatial_tangent.cpp)
    target_compile_features(spatial-tangent-check PRIVATE cxx_std_20)
    target_include_directories(spatial-tangent-check PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(spatial-tangent-check PRIVATE -fno-fast-math -ffp-contract=off)
    endif()
    add_test(NAME spatial-tangent COMMAND spatial-tangent-check)
    add_executable(reconstruction-tangent-check tests/reconstruction_tangent.cpp)
    target_compile_features(reconstruction-tangent-check PRIVATE cxx_std_20)
    target_include_directories(reconstruction-tangent-check PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(reconstruction-tangent-check PRIVATE -fno-fast-math -ffp-contract=off)
    endif()
    add_test(NAME reconstruction-tangent COMMAND reconstruction-tangent-check)
    add_executable(port-tangent-check tests/port_tangent.cpp)
    target_compile_features(port-tangent-check PRIVATE cxx_std_20)
    target_include_directories(port-tangent-check PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(port-tangent-check PRIVATE -fno-fast-math -ffp-contract=off)
    endif()
    add_test(NAME port-tangent COMMAND port-tangent-check)
    add_executable(terminal-port-tangent-check tests/terminal_port_tangent.cpp)
    target_compile_features(terminal-port-tangent-check PRIVATE cxx_std_20)
    target_include_directories(terminal-port-tangent-check PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(terminal-port-tangent-check PRIVATE -fno-fast-math -ffp-contract=off)
    endif()
    add_test(NAME terminal-port-tangent COMMAND terminal-port-tangent-check)
    add_executable(junction-tangent-check tests/junction_tangent.cpp)
    target_compile_features(junction-tangent-check PRIVATE cxx_std_20)
    target_include_directories(junction-tangent-check PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(junction-tangent-check PRIVATE -fno-fast-math -ffp-contract=off)
    endif()
    add_test(NAME junction-tangent COMMAND junction-tangent-check)
endfunction()
if(EONCARDIO1D_PORT_TESTS_ONLY)
    enable_testing()
    eon_add_port_tests()
    return()
endif()

enable_language(Fortran)

if (${CMAKE_SYSTEM_NAME} MATCHES "Darwin")
    set(MACOSX TRUE)
endif()

if(MACOSX)
set(CMAKE_PREFIX_PATH ${HOMEBREW_PREFIX})
endif()


OPTION(BUILD_SHARED_LIBS "Build using shared libraries" OFF)
option(HREATS_BUILD_TESTS "Build numerical and optimization checks for CTest" OFF)
option(HREATS_NATIVE "Optimize Release builds for this CPU" ON)
option(HREATS_STRICT_FP "Use strict floating point for reference runs" OFF)
option(HREATS_HLL_SIMD "Vectorize the non-transport interior HLL loop" ON)
option(HREATS_HLL_ALGEBRA "Use the factored non-transport HLL formula" OFF)
option(HREATS_NODE_PLAN "Balance independent junction and boundary jobs" ON)
OPTION (USE_OpenMP "Use OpenMP to enable <omp.h>" ON)
OPTION(USE_ADIOS2 "Enable ADIOS2 support" OFF) # high performance I/O
OPTION(USE_TRANSPORT "Enable transport equation" OFF) # 



if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
    set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS
            Debug
            Release
            RelWithDebInfo
            MinSizeRel
    )
endif()

message("\nFind third party packages...")
file(GLOB _macro_files "cmake/*.cmake")
foreach(_file ${_macro_files})
  message(STATUS "Include ${_file}")
  include(${_file})
endforeach()
message("\n")


set(mySource VesselPlan.cpp NodePlan.cpp NetworkStorage.cpp RunOutput.cpp Artery.cpp ArteryNode.cpp boundaryConditions.cpp heartModel.cpp tuneWK.cpp CoupledNetwork.cpp)

message("${CMAKE_BINARY_DIR}")



# std::span for non-owning vessel fields
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_FLAGS_DEBUG "-g -Wall -O0")
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    if(HREATS_NATIVE)
        string(APPEND CMAKE_CXX_FLAGS_RELEASE " -march=native -mtune=native")
    endif()
    if(HREATS_STRICT_FP)
        string(APPEND CMAKE_CXX_FLAGS_RELEASE " -fno-fast-math -ffp-contract=off")
    else()
        string(APPEND CMAKE_CXX_FLAGS_RELEASE " -ffast-math -fno-finite-math-only")
    endif()
endif()

add_subdirectory(SmallTree)
list(APPEND EXTRA_LIBS SmallTree)

add_library(eoncardio1d STATIC ${mySource})
add_library(EON::Cardio1D ALIAS eoncardio1d)
add_executable(${PROJECT_NAME} main.cpp)
set(HREATS_FEATURES)
# Preserve the original flux in strict reference builds and the transport solver.
if(NOT USE_TRANSPORT AND NOT HREATS_STRICT_FP)
    if(USE_OpenMP AND HREATS_HLL_SIMD)
        list(APPEND HREATS_FEATURES HREATS_HLL_SIMD)
    endif()
    if(HREATS_HLL_ALGEBRA)
        list(APPEND HREATS_FEATURES HREATS_HLL_ALGEBRA)
    endif()
endif()
if(USE_OpenMP AND HREATS_NODE_PLAN AND NOT USE_TRANSPORT)
    list(APPEND HREATS_FEATURES HREATS_NODE_PLAN)
endif()
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    # Keep the WK parameter and convergence checks in standard floating-point mode.
    set_property(SOURCE tuneWK.cpp boundaryConditions.cpp ArteryNode.cpp APPEND PROPERTY COMPILE_OPTIONS "-fno-fast-math")
endif()
target_compile_definitions(eoncardio1d PRIVATE ${HREATS_FEATURES})
target_compile_features(eoncardio1d PUBLIC cxx_std_20)
target_include_directories(eoncardio1d PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(eoncardio1d PUBLIC yaml-cpp::yaml-cpp ${ADIOS2_LIBRARIES} ${PC_MUPARSER_LIBRARIES} ${EXTRA_LIBS})
if(USE_OpenMP)
    target_link_libraries(eoncardio1d PUBLIC OpenMP::OpenMP_CXX)
endif()
foreach(feature USE_TRANSPORT USE_ADIOS2 USE_MUPARSER)
    if(${feature})
        target_compile_definitions(eoncardio1d PUBLIC ${feature})
    endif()
endforeach()
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    set_property(SOURCE CoupledNetwork.cpp APPEND PROPERTY COMPILE_OPTIONS "-fno-fast-math")
endif()
target_compile_definitions(${PROJECT_NAME} PRIVATE ${HREATS_FEATURES})
target_link_libraries(${PROJECT_NAME} PRIVATE EON::Cardio1D)

set(EONCARDIO0D_SOURCE_DIR "" CACHE PATH "Optional EONCardio0D checkout for the closed-loop bridge")
option(EONCARDIO0D_NUMERIC_ONLY "Link upstream 0D numerical sources without configuration parsers; validation only" OFF)
if(EONCARDIO0D_SOURCE_DIR AND NOT TARGET EON::Cardio0D)
    if(EONCARDIO0D_NUMERIC_ONLY)
        add_library(eoncardio0d_numeric STATIC
            "${EONCARDIO0D_SOURCE_DIR}/src/network.cpp"
            "${EONCARDIO0D_SOURCE_DIR}/src/rk4.cpp"
            "${EONCARDIO0D_SOURCE_DIR}/src/mynard.cpp"
            "${EONCARDIO0D_SOURCE_DIR}/src/coronary.cpp")
        target_include_directories(eoncardio0d_numeric PUBLIC "${EONCARDIO0D_SOURCE_DIR}/include")
        target_compile_features(eoncardio0d_numeric PUBLIC cxx_std_17)
        add_library(EON::Cardio0D ALIAS eoncardio0d_numeric)
    else()
        # The upstream C++17 API uses filesystem::u8string() as std::string.
        # Do not let the 1D C++20 global default change upstream translation units.
        function(eon_add_cardio0d_subproject)
            set(CMAKE_CXX_STANDARD 17)
            set(CMAKE_CXX_STANDARD_REQUIRED ON)
            add_subdirectory("${EONCARDIO0D_SOURCE_DIR}" "${CMAKE_CURRENT_BINARY_DIR}/cardio0d" EXCLUDE_FROM_ALL)
        endfunction()
        eon_add_cardio0d_subproject()
    endif()
endif()
if(HREATS_BUILD_TESTS)
    enable_testing()
    add_executable(optimization-check tests/optimization.cpp NodePlan.cpp)
    target_compile_definitions(optimization-check PRIVATE ${HREATS_FEATURES})
    target_include_directories(optimization-check PRIVATE include)
    target_link_libraries(optimization-check yaml-cpp::yaml-cpp ${ADIOS2_LIBRARIES} ${PC_MUPARSER_LIBRARIES})
    add_test(NAME optimization COMMAND optimization-check)
    add_executable(vein-check tests/vein.cpp)
    target_include_directories(vein-check PRIVATE include)
    add_test(NAME vein-law COMMAND vein-check)
    add_executable(network-residual-layout-check tests/network_residual_layout.cpp)
    target_include_directories(network-residual-layout-check PRIVATE include)
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(network-residual-layout-check PRIVATE -fno-fast-math -ffp-contract=off)
    endif()
    add_test(NAME network-residual-layout COMMAND network-residual-layout-check)
    eon_add_port_tests()
    if(NOT USE_TRANSPORT AND NOT USE_ADIOS2)
        add_executable(stenosis-network-check tests/stenosis_network.cpp)
        target_link_libraries(stenosis-network-check PRIVATE EON::Cardio1D)
        add_executable(coupling-stenosis-config-check tests/coupling_stenosis_config.cpp)
        target_link_libraries(coupling-stenosis-config-check PRIVATE EON::Cardio1D)
        add_test(NAME coupling-stenosis-config COMMAND coupling-stenosis-config-check)
        add_executable(coupling-stenosis-transaction-check tests/coupling_stenosis_transaction.cpp)
        target_link_libraries(coupling-stenosis-transaction-check PRIVATE EON::Cardio1D)
        add_test(NAME coupling-stenosis-transaction COMMAND coupling-stenosis-transaction-check serial)
        if(USE_OpenMP)
            add_test(NAME coupling-stenosis-transaction-parallel COMMAND coupling-stenosis-transaction-check parallel)
            set_tests_properties(coupling-stenosis-transaction-parallel PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=2;OMP_DYNAMIC=FALSE")
        endif()
        add_executable(coupling-balanced-taper-check tests/coupling_balanced_taper.cpp)
        target_link_libraries(coupling-balanced-taper-check PRIVATE EON::Cardio1D)
        add_test(NAME coupling-balanced-taper COMMAND coupling-balanced-taper-check)
        set_tests_properties(coupling-balanced-taper PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=2")
        add_executable(coupling-lts-network-check tests/coupling_lts_network.cpp)
        target_link_libraries(coupling-lts-network-check PRIVATE EON::Cardio1D)
        add_test(NAME coupling-lts-network COMMAND coupling-lts-network-check)
        set_tests_properties(coupling-lts-network PROPERTIES TIMEOUT 90 ENVIRONMENT "OMP_NUM_THREADS=2;OMP_DYNAMIC=FALSE")
        add_executable(coupling-lts-reuse-check tests/coupling_lts_reuse.cpp)
        target_link_libraries(coupling-lts-reuse-check PRIVATE EON::Cardio1D)
        add_test(NAME coupling-lts-reuse COMMAND coupling-lts-reuse-check)
        set_tests_properties(coupling-lts-reuse PROPERTIES TIMEOUT 90 ENVIRONMENT "OMP_NUM_THREADS=2;OMP_DYNAMIC=FALSE")
        add_executable(coupling-network-check tests/coupling_network.cpp)
        target_link_libraries(coupling-network-check PRIVATE EON::Cardio1D)
        add_test(NAME coupling-network COMMAND coupling-network-check)
        set_tests_properties(coupling-network PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=2")
        add_executable(coupling-cell-residual-check tests/coupling_cell_residual.cpp)
        target_link_libraries(coupling-cell-residual-check PRIVATE EON::Cardio1D)
        add_test(NAME coupling-cell-residual COMMAND coupling-cell-residual-check)
        set_tests_properties(coupling-cell-residual PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=2")
        add_executable(native-spatial-tangent-check tests/native_spatial_tangent.cpp)
        target_link_libraries(native-spatial-tangent-check PRIVATE EON::Cardio1D)
        add_test(NAME native-spatial-tangent COMMAND native-spatial-tangent-check)
        set_tests_properties(native-spatial-tangent PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=2")
        add_executable(native-reconstruction-tangent-check tests/native_reconstruction_tangent.cpp)
        target_link_libraries(native-reconstruction-tangent-check PRIVATE EON::Cardio1D)
        add_test(NAME native-reconstruction-tangent COMMAND native-reconstruction-tangent-check)
        set_tests_properties(native-reconstruction-tangent PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=2")
        add_executable(native-terminal-port-tangent-check tests/native_terminal_port_tangent.cpp)
        target_link_libraries(native-terminal-port-tangent-check PRIVATE EON::Cardio1D)
        add_test(NAME native-terminal-port-tangent COMMAND native-terminal-port-tangent-check)
        set_tests_properties(native-terminal-port-tangent PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=2")
        add_executable(native-port-tangent-check tests/native_port_tangent.cpp)
        target_link_libraries(native-port-tangent-check PRIVATE EON::Cardio1D)
        add_test(NAME native-port-tangent COMMAND native-port-tangent-check)
        set_tests_properties(native-port-tangent PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=2")
        add_executable(native-network-jvp-check tests/native_network_jvp.cpp)
        target_link_libraries(native-network-jvp-check PRIVATE EON::Cardio1D)
        add_test(NAME native-network-jvp COMMAND native-network-jvp-check)
        set_tests_properties(native-network-jvp PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=2")
        add_executable(coupling-impedance-check tests/coupling_impedance.cpp)
        target_link_libraries(coupling-impedance-check PRIVATE EON::Cardio1D)
        if(USE_OpenMP)
            add_test(NAME coupling-impedance COMMAND coupling-impedance-check --parallel)
        else()
            add_test(NAME coupling-impedance COMMAND coupling-impedance-check)
        endif()
        set_tests_properties(coupling-impedance PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=2;OMP_DYNAMIC=FALSE")
        add_executable(boileau-loaded-network tests/boileau_loaded_network.cpp)
        target_link_libraries(boileau-loaded-network PRIVATE EON::Cardio1D)
        add_test(NAME coupling-mesh-plan COMMAND ${CMAKE_COMMAND}
            "-DEXE=$<TARGET_FILE:boileau-loaded-network>"
            "-DCONFIG=${CMAKE_CURRENT_SOURCE_DIR}/input/cca/cca.yaml"
            "-DWORK=${CMAKE_CURRENT_BINARY_DIR}/mesh-plan-test" "-DPARALLEL=${USE_OpenMP}"
            -P "${CMAKE_CURRENT_SOURCE_DIR}/tests/check_mesh_plan.cmake")
        set_tests_properties(coupling-mesh-plan PROPERTIES TIMEOUT 90 ENVIRONMENT "OMP_NUM_THREADS=2;OMP_DYNAMIC=FALSE")
        set(_loaded_parallel_arg)
        if(USE_OpenMP)
            set(_loaded_parallel_arg --parallel)
        endif()
        foreach(_case cca uta ibif)
            if(_case STREQUAL "cca")
                set(_input input/cca/cca.yaml)
            elseif(_case STREQUAL "uta")
                set(_input input/uta_xiao2014/uta.yaml)
            else()
                set(_input input/ibif/ibif.yaml)
            endif()
            add_test(NAME boileau-${_case}-smoke COMMAND boileau-loaded-network
                "${CMAKE_CURRENT_SOURCE_DIR}/${_input}" 0.004 1
                "${CMAKE_CURRENT_BINARY_DIR}/boileau-${_case}-smoke.csv" ${_loaded_parallel_arg})
            set_tests_properties(boileau-${_case}-smoke PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=2;OMP_DYNAMIC=FALSE")
        endforeach()
        # Large supplied networks: a one-period native regression, not literature closure.
        add_test(NAME boileau-matthys-strict-smoke COMMAND boileau-loaded-network
            "${CMAKE_CURRENT_SOURCE_DIR}/input/matthys2007/Matthys2007.yaml" 0.008 1
            "${CMAKE_CURRENT_BINARY_DIR}/boileau-matthys-strict-smoke.csv" --strict-junction ${_loaded_parallel_arg})
        add_test(NAME boileau-adan-strict-smoke COMMAND boileau-loaded-network
            "${CMAKE_CURRENT_SOURCE_DIR}/input/adan56/adan56.yaml" 0.008 1
            "${CMAKE_CURRENT_BINARY_DIR}/boileau-adan-strict-smoke.csv" --strict-junction
            --initial-pressure 10000 --initial-load-pressure 10000 ${_loaded_parallel_arg})
        set_tests_properties(boileau-matthys-strict-smoke boileau-adan-strict-smoke PROPERTIES
            ENVIRONMENT "OMP_NUM_THREADS=2;OMP_DYNAMIC=FALSE" TIMEOUT 180)
        add_test(NAME boileau-matthys-direct-smoke COMMAND boileau-loaded-network
            "${CMAKE_CURRENT_SOURCE_DIR}/input/matthys2007/Matthys2007.yaml" 0.008 1
            "${CMAKE_CURRENT_BINARY_DIR}/boileau-matthys-direct-smoke.csv"
            --strict-junction --balanced --direct-terminal ${_loaded_parallel_arg})
        add_test(NAME boileau-adan-direct-smoke COMMAND boileau-loaded-network
            "${CMAKE_CURRENT_SOURCE_DIR}/input/adan56/adan56.yaml" 0.008 1
            "${CMAKE_CURRENT_BINARY_DIR}/boileau-adan-direct-smoke.csv"
            --strict-junction --balanced --direct-terminal
            --initial-pressure 10000 --initial-load-pressure 10000 ${_loaded_parallel_arg})
        set_tests_properties(boileau-matthys-direct-smoke boileau-adan-direct-smoke PROPERTIES
            ENVIRONMENT "OMP_NUM_THREADS=2;OMP_DYNAMIC=FALSE" TIMEOUT 180)
        add_test(NAME boileau-matthys-lts-smoke COMMAND boileau-loaded-network
            "${CMAKE_CURRENT_SOURCE_DIR}/input/matthys2007/Matthys2007.yaml" 0.004 1
            "${CMAKE_CURRENT_BINARY_DIR}/boileau-matthys-lts-smoke.csv"
            --strict-junction --balanced --direct-terminal --local-time 2 ${_loaded_parallel_arg})
        add_test(NAME boileau-adan-lts-smoke COMMAND boileau-loaded-network
            "${CMAKE_CURRENT_SOURCE_DIR}/input/adan56/adan56.yaml" 0.004 1
            "${CMAKE_CURRENT_BINARY_DIR}/boileau-adan-lts-smoke.csv"
            --strict-junction --balanced --direct-terminal --local-time 2
            --initial-pressure 10000 --initial-load-pressure 10000 ${_loaded_parallel_arg})
        set_tests_properties(boileau-matthys-lts-smoke boileau-adan-lts-smoke PROPERTIES
            ENVIRONMENT "OMP_NUM_THREADS=2;OMP_DYNAMIC=FALSE" TIMEOUT 180)
        add_executable(boileau-single-pulse tests/boileau_single_pulse.cpp)
        target_link_libraries(boileau-single-pulse PRIVATE EON::Cardio1D)
        add_test(NAME boileau-pulse-smoke COMMAND boileau-single-pulse 1000 0 "${CMAKE_CURRENT_BINARY_DIR}/boileau-smoke.csv" mc)
        set_tests_properties(boileau-pulse-smoke PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=2;OMP_DYNAMIC=FALSE")
        add_executable(coupling-valve-network-check tests/coupling_valve_network.cpp)
        target_link_libraries(coupling-valve-network-check PRIVATE EON::Cardio1D)
        add_test(NAME coupling-valve-network COMMAND coupling-valve-network-check)
        set_tests_properties(coupling-valve-network PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=2;OMP_DYNAMIC=FALSE")
        if(TARGET EON::Cardio0D)
            add_executable(coupling-cardio0d-bridge-check tests/coupling_cardio0d_bridge.cpp)
            target_link_libraries(coupling-cardio0d-bridge-check PRIVATE EON::Cardio1D EON::Cardio0D)
            add_test(NAME coupling-cardio0d-bridge COMMAND coupling-cardio0d-bridge-check)
            add_executable(coupling-rk4-bridge-check tests/coupling_rk4_bridge.cpp)
            target_link_libraries(coupling-rk4-bridge-check PRIVATE EON::Cardio1D EON::Cardio0D)
            add_test(NAME coupling-rk4-bridge COMMAND coupling-rk4-bridge-check)
            add_executable(coupling-waveform-check tests/coupling_waveform.cpp)
            target_link_libraries(coupling-waveform-check PRIVATE EON::Cardio1D EON::Cardio0D)
            add_test(NAME coupling-waveform COMMAND coupling-waveform-check)
            add_executable(coupling-many-ports-check tests/coupling_many_ports.cpp)
            target_link_libraries(coupling-many-ports-check PRIVATE EON::Cardio1D EON::Cardio0D)
            add_executable(coupling-rk4-closed-loop-check tests/coupling_rk4_closed_loop.cpp)
            target_link_libraries(coupling-rk4-closed-loop-check PRIVATE EON::Cardio1D EON::Cardio0D)
            if(USE_OpenMP)
                add_test(NAME coupling-many-ports COMMAND coupling-many-ports-check --parallel)
                set_tests_properties(coupling-many-ports PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=2;OMP_DYNAMIC=FALSE")
                add_test(NAME coupling-krylov-native COMMAND coupling-rk4-closed-loop-check --parallel --krylov --time 0.04)
                set_tests_properties(coupling-krylov-native PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=2;OMP_DYNAMIC=FALSE")
                add_test(NAME coupling-waveform-native COMMAND coupling-rk4-closed-loop-check --parallel --waveform --time 0.04)
                set_tests_properties(coupling-waveform-native PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=2;OMP_DYNAMIC=FALSE")
                add_test(NAME coupling-rk4-closed-loop COMMAND coupling-rk4-closed-loop-check --parallel)
                set_tests_properties(coupling-rk4-closed-loop PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=2;OMP_DYNAMIC=FALSE")
            else()
                add_test(NAME coupling-many-ports COMMAND coupling-many-ports-check)
                add_test(NAME coupling-krylov-native COMMAND coupling-rk4-closed-loop-check --krylov --time 0.04)
                add_test(NAME coupling-waveform-native COMMAND coupling-rk4-closed-loop-check --waveform --time 0.04)
                add_test(NAME coupling-rk4-closed-loop COMMAND coupling-rk4-closed-loop-check)
            endif()
            add_executable(coupling-closed-loop-check tests/coupling_closed_loop.cpp)
            target_link_libraries(coupling-closed-loop-check PRIVATE EON::Cardio1D EON::Cardio0D)
            if(USE_OpenMP)
                add_test(NAME coupling-closed-loop COMMAND coupling-closed-loop-check --parallel)
                add_test(NAME coupling-closed-loop-lts COMMAND coupling-closed-loop-check --parallel --local-time)
                set_tests_properties(coupling-closed-loop coupling-closed-loop-lts PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=2;OMP_DYNAMIC=FALSE")
            else()
                add_test(NAME coupling-closed-loop COMMAND coupling-closed-loop-check)
                add_test(NAME coupling-closed-loop-lts COMMAND coupling-closed-loop-check --local-time)
            endif()
            set_tests_properties(coupling-closed-loop-lts PROPERTIES TIMEOUT 90)
        endif()
    endif()
endif()

# target_link_libraries(${PROJECT_NAME} yaml-cpp::yaml-cpp adios2::adios2 ${EXTRA_LIBS})
# target_link_libraries(${PROJECT_NAME} ${YAML_CPP_LIBRARIES}  ${ADIOS2_LIBRARIES} ${EXTRA_LIBS})

#
#add_custom_command(
#        TARGET ${PROJECT_NAME} POST_BUILD
#        COMMAND ${CMAKE_COMMAND} -E copy_directory
#        ${CMAKE_SOURCE_DIR}/input
#        ${CMAKE_CURRENT_BINARY_DIR}/input)
#
#
#
#add_custom_target(run
#        COMMAND ${PROJECT_NAME}
#        DEPENDS ${PROJECT_NAME}
#        COMMENT "Run ${TARGET} with ${CMAKE_BUILD_TYPE} configuration"
#        WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
#    )
