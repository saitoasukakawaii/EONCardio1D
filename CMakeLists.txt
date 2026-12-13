cmake_minimum_required(VERSION 3.12...3.14)
project(HREATS-TFBLAB VERSION 0.1.0 LANGUAGES CXX)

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


set(mySource main.cpp VesselPlan.cpp NodePlan.cpp NetworkStorage.cpp RunOutput.cpp Artery.cpp ArteryNode.cpp boundaryConditions.cpp heartModel.cpp tuneWK.cpp)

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

add_executable(${PROJECT_NAME} ${mySource})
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
    set_property(SOURCE tuneWK.cpp APPEND PROPERTY COMPILE_OPTIONS "-fno-fast-math")
endif()
target_compile_definitions(${PROJECT_NAME} PRIVATE ${HREATS_FEATURES})
target_include_directories(${PROJECT_NAME} PUBLIC include)
target_link_libraries(${PROJECT_NAME} yaml-cpp::yaml-cpp Eigen3::Eigen ${ADIOS2_LIBRARIES} ${PC_MUPARSER_LIBRARIES} ${EXTRA_LIBS})

if(HREATS_BUILD_TESTS)
    enable_testing()
    add_executable(optimization-check tests/optimization.cpp NodePlan.cpp)
    target_compile_definitions(optimization-check PRIVATE ${HREATS_FEATURES})
    target_include_directories(optimization-check PRIVATE include)
    target_link_libraries(optimization-check yaml-cpp::yaml-cpp Eigen3::Eigen ${ADIOS2_LIBRARIES} ${PC_MUPARSER_LIBRARIES})
    add_test(NAME optimization COMMAND optimization-check)
    add_executable(vein-check tests/vein.cpp)
    target_include_directories(vein-check PRIVATE include)
    add_test(NAME vein-law COMMAND vein-check)
endif()

# target_link_libraries(${PROJECT_NAME} yaml-cpp::yaml-cpp Eigen3::Eigen adios2::adios2 ${EXTRA_LIBS})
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
