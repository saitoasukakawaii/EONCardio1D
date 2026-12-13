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
target_link_libraries(SmallTree PRIVATE PkgConfig::FFTW3)
if(UNIX)
    target_link_libraries(SmallTree PRIVATE m)
endif()
