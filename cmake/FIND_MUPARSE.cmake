
# 如果开启了 USE_TRANSPORT，强制查找 muparser
if(USE_TRANSPORT)
    message(STATUS "Transport equation enabled. Searching for muparser...")
    find_package(PkgConfig REQUIRED)
    pkg_check_modules(PC_MUPARSER REQUIRED muparser)
    message("find muparser include: ${PC_MUPARSER_INCLUDE_DIRS}")
    message("find muparser libs: ${PC_MUPARSER_LIBRARIES}")
    include_directories("${PC_MUPARSER_INCLUDE_DIRS}")
    add_definitions(-DUSE_TRANSPORT)
    add_definitions(-DUSE_MUPARSER)
else()
    # 如果没有启用 A，允许手动设置 muparser 是否查找
    option(USE_MUPARSER "Enable feature muparser" OFF)  # 允许手动启用或禁用 B

    if(USE_MUPARSER)
        message(STATUS "muparser enabled. Searching for muparser...")
        find_package(PkgConfig REQUIRED)
        pkg_check_modules(PC_MUPARSER REQUIRED muparser)
        message("find muparser include: ${PC_MUPARSER_INCLUDE_DIRS}")
        message("find muparser libs: ${PC_MUPARSER_LIBRARIES}")
        include_directories("${PC_MUPARSER_INCLUDE_DIRS}")
        add_definitions(-DUSE_MUPARSER)
    else()
        message(STATUS "muparser disabled. Skipping search for muparser.")
    endif()
endif()
