# Respect a parent-provided target, a preinstalled prefix, or an explicit
# staged upstream source checkout before attempting any network fetch.
set(EONCARDIO1D_YAML_SOURCE_DIR "" CACHE PATH "Optional yaml-cpp 0.8 source directory")
# The pinned 0.8.0 checkout declares cmake_minimum_required(VERSION 3.4).
# CMake 4 removed that compatibility level. Scope the policy floor to
# this third-party build and preserve stricter caller settings.
function(eoncardio1d_add_yaml_source)
    if(CMAKE_VERSION VERSION_GREATER_EQUAL 4.0 AND
       (NOT DEFINED CMAKE_POLICY_VERSION_MINIMUM OR CMAKE_POLICY_VERSION_MINIMUM VERSION_LESS 3.5))
        set(CMAKE_POLICY_VERSION_MINIMUM 3.5)
    endif()
    set(YAML_CPP_BUILD_TESTS OFF CACHE BOOL "")
    set(YAML_CPP_BUILD_TOOLS OFF CACHE BOOL "")
    if(EONCARDIO1D_YAML_SOURCE_DIR)
        if(NOT EXISTS "${EONCARDIO1D_YAML_SOURCE_DIR}/CMakeLists.txt")
            message(FATAL_ERROR "Invalid EONCARDIO1D_YAML_SOURCE_DIR")
        endif()
        add_subdirectory("${EONCARDIO1D_YAML_SOURCE_DIR}" "${CMAKE_CURRENT_BINARY_DIR}/yaml-cpp" EXCLUDE_FROM_ALL)
    else()
        include(FetchContent)
        FetchContent_Declare(yaml-cpp
            GIT_REPOSITORY https://github.com/jbeder/yaml-cpp
            GIT_TAG f7320141120f720aecc4c32be25586e7da9eb978) # 0.8.0
        FetchContent_MakeAvailable(yaml-cpp)
    endif()
endfunction()
if(NOT TARGET yaml-cpp::yaml-cpp AND NOT EONCARDIO1D_YAML_SOURCE_DIR)
    find_package(yaml-cpp 0.8 CONFIG QUIET)
endif()
if(NOT TARGET yaml-cpp::yaml-cpp)
    if(NOT EONCARDIO1D_YAML_SOURCE_DIR AND NOT EONCARDIO1D_ALLOW_FETCH_DEPS)
        message(FATAL_ERROR "Missing yaml-cpp 0.8; use CMAKE_PREFIX_PATH or EONCARDIO1D_YAML_SOURCE_DIR")
    endif()
    eoncardio1d_add_yaml_source()
endif()
if(NOT TARGET yaml-cpp::yaml-cpp)
    message(FATAL_ERROR "yaml-cpp discovery did not provide yaml-cpp::yaml-cpp")
endif()
