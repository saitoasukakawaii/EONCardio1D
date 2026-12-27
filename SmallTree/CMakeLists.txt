find_package(PkgConfig REQUIRED)
pkg_check_modules(FFTW3 REQUIRED IMPORTED_TARGET fftw3>=3.3.10)
# The legacy Fortran API needs fftw3.f even when pkg-config suppresses the
# compiler's default include directory. Do not silently use an ABI stub.
find_path(FFTW3_FORTRAN_INCLUDE_DIR NAMES fftw3.f
    HINTS ${FFTW3_INCLUDE_DIRS} ${FFTW3_INCLUDEDIR})
if(NOT FFTW3_FORTRAN_INCLUDE_DIR)
    message(FATAL_ERROR "FFTW3 Fortran include fftw3.f missing; install the development package or set CMAKE_PREFIX_PATH")
endif()
message(STATUS "FFTW ${FFTW3_VERSION}: ${FFTW3_FORTRAN_INCLUDE_DIR}")
add_library(SmallTree STATIC f90_tools.f90 impedance_init_sub.f90 impedance_sub.f90 root_imp.f90 special_functions.f90)
target_include_directories(SmallTree PRIVATE ${FFTW3_FORTRAN_INCLUDE_DIR} INTERFACE ${CMAKE_CURRENT_SOURCE_DIR})
# TreeHistory.cpp in the consuming C++ target also includes fftw3.h.
target_link_libraries(SmallTree PUBLIC PkgConfig::FFTW3)
if(UNIX)
    target_link_libraries(SmallTree PRIVATE m)
endif()

# When a C++-only parent adds this subproject, the Fortran compiler's
# implicit runtime information is scoped to our directory. Export the
# extra libraries/directories on the static target explicitly, rather
# than require all downstream C++ projects to enable Fortran themselves.
set(_fortran_runtime ${CMAKE_Fortran_IMPLICIT_LINK_LIBRARIES})
foreach(_lib IN LISTS CMAKE_CXX_IMPLICIT_LINK_LIBRARIES)
    list(REMOVE_ITEM _fortran_runtime "${_lib}")
endforeach()
if(_fortran_runtime)
    target_link_libraries(SmallTree INTERFACE ${_fortran_runtime})
    set(_fortran_dirs ${CMAKE_Fortran_IMPLICIT_LINK_DIRECTORIES})
    foreach(_dir IN LISTS CMAKE_CXX_IMPLICIT_LINK_DIRECTORIES)
        list(REMOVE_ITEM _fortran_dirs "${_dir}")
    endforeach()
    if(_fortran_dirs)
        target_link_directories(SmallTree INTERFACE ${_fortran_dirs})
    endif()
endif()
