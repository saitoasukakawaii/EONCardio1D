find_package(PkgConfig REQUIRED)
pkg_check_modules(FFTW3 REQUIRED fftw3)
message("find fftw3 include: ${FFTW3_INCLUDE_DIRS}")
message("find fftw3 libs: ${FFTW3_LIBRARIES}")

include_directories(${FFTW3_INCLUDE_DIRS})

add_library(SmallTree STATIC f90_tools.f90 impedance_init_sub.f90 impedance_sub.f90 root_imp.f90 special_functions.f90)

target_link_libraries(SmallTree PRIVATE ${FFTW3_LIBRARIES})
target_include_directories(SmallTree
        INTERFACE ${CMAKE_CURRENT_SOURCE_DIR}
        )
