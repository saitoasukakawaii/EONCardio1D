find_package(yaml-cpp 0.8)

IF(yaml-cpp_FOUND)
    message("find yaml-cpp version: ${yaml-cpp_VERSION}")
    message("find yaml-cpp include dir: ${YAML_CPP_INCLUDE_DIR}")
    message("find yaml-cpp lib: ${YAML_CPP_LIBRARIES}")
ELSE()
    include(FetchContent)
    FetchContent_Declare(
        yaml-cpp
        GIT_REPOSITORY https://github.com/jbeder/yaml-cpp
        GIT_TAG        f7320141120f720aecc4c32be25586e7da9eb978) # 0.8.0
    FetchContent_MakeAvailable(yaml-cpp)
    message("Fetch yaml-cpp from github, version is: ${yaml-cpp_VERSION}")
ENDIF()

include_directories(${YAML_CPP_INCLUDE_DIR})