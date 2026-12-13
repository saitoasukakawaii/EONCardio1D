find_package (Eigen3 3.4)


IF( Eigen3_FOUND )
    message("find Eigen3 version: ${Eigen3_VERSION}")
    message("find Eigen3 include dir: ${EIGEN3_INCLUDE_DIR}")
ELSE()
    include(FetchContent)
    FetchContent_Declare(
        Eigen3
        GIT_REPOSITORY https://gitlab.com/libeigen/eigen.git
        GIT_TAG        3147391d946bb4b6c68edd901f2add6ac1f31f8c) # 3.4
    FetchContent_MakeAvailable(Eigen3)
    message("Fetch Eigen3 from gitlab, version is: ${Eigen3_VERSION}")
ENDIF()

include_directories(${EIGEN3_INCLUDE_DIR})