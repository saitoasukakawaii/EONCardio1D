if(USE_OpenMP AND NOT TARGET OpenMP::OpenMP_CXX)
    # Homebrew's libomp is keg-only. Give FindOpenMP search hints while
    # leaving the selected compiler and any explicit prefixes in control.
    if(APPLE AND CMAKE_CXX_COMPILER_ID MATCHES "Clang")
        foreach(_prefix IN ITEMS "${HOMEBREW_PREFIX}" "$ENV{HOMEBREW_PREFIX}"
                                 "/opt/homebrew" "/usr/local")
            if(_prefix AND IS_DIRECTORY "${_prefix}/opt/libomp")
                list(APPEND CMAKE_PREFIX_PATH "${_prefix}/opt/libomp")
            endif()
        endforeach()
    endif()
    # Only C++ uses OpenMP. The imported target carries both the compiler
    # options and the actual runtime library selected by the link probe.
    find_package(OpenMP REQUIRED COMPONENTS CXX)
endif()
