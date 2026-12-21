cmake_minimum_required(VERSION 3.15)
project(SHARPLIB LANGUAGES CXX)

## C++17 is the library standard. cxx_std_17 below is only a minimum, so
## without this every target compiles at the compiler's default (C++20 on
## GCC 16+), where fmt's compile-time format checks reject the bindings'
## runtime doc templates.
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")

include(GitVersion)
get_project_version()

configure_file(
    include/SHARPlib/version.h.in
    include/SHARPlib/version.h
)

if(NOT PROJECT_VERSION)
    set(PROJECT_VERSION "${PROJECT_VERSION_MAJOR}.${PROJECT_VERSION_MINOR}.${PROJECT_VERSION_PATCH}")
endif()

include(CMakePackageConfigHelpers)
include(GNUInstallDirs)
include(CTest)

option(BUILD_PYBIND "Build python bindings with nanobind" OFF)
option(NO_QC "Disable QC checks for missing/NaN values in SHARPlib" OFF)
option(WARNINGS_AS_ERRORS "Treat compiler warnings as errors" ON) 
option(BUILD_SHARED_LIBS "Build shared libraries" OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

## The Python bindings build every target with LTO in Release and MinSizeRel
## so that calc can inline SHARPlib's functions. Mixing LTO and non-LTO
## targets breaks Clang links, so it is all or nothing. Setting
## CMAKE_INTERPROCEDURAL_OPTIMIZATION yourself overrides this.
if(BUILD_PYBIND AND NOT DEFINED CMAKE_INTERPROCEDURAL_OPTIMIZATION)
    include(CheckIPOSupported)
    check_ipo_supported(RESULT HAS_IPO)
    if(HAS_IPO)
        set(CMAKE_INTERPROCEDURAL_OPTIMIZATION_RELEASE ON)
        set(CMAKE_INTERPROCEDURAL_OPTIMIZATION_MINSIZEREL ON)
    else()
        message(STATUS "LTO is not supported, building without it")
    endif()
endif()

file(GLOB_RECURSE SOURCES CONFIGURE_DEPENDS 
    "src/SHARPlib/*.cpp" 
)

add_library(SHARPlib ${SOURCES})

## fmt only formats error messages inside the library, so consumers
## don't inherit it and can bring their own version.
target_compile_definitions(SHARPlib PRIVATE FMT_HEADER_ONLY)

target_include_directories(SHARPlib PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)
target_include_directories(SHARPlib PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/external/fmt/include
)

target_compile_features(SHARPlib PUBLIC cxx_std_17)
set_target_properties(SHARPlib PROPERTIES 
    POSITION_INDEPENDENT_CODE ON
    MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>DLL"
)

if(MSVC)
    target_compile_options(SHARPlib PRIVATE
        /W3 /utf-8 /fp:precise
        /wd4244 /wd4305
        $<$<BOOL:${WARNINGS_AS_ERRORS}>:/WX>
    )
else()
    target_compile_options(SHARPlib PRIVATE
        -Wall -Wextra -Wpedantic -Wdouble-promotion
        $<$<BOOL:${WARNINGS_AS_ERRORS}>:-Werror>
        $<$<CONFIG:Release>:-ftree-vectorize -funroll-loops>
    )

    ## With PIC, GCC assumes every global function can be interposed and
    ## won't inline calls between them. Clang only accepts the flag for
    ## ELF targets and warns on Mach-O and COFF, which CMake doesn't
    ## count as a failed check without -Werror.
    include(CheckCXXCompilerFlag)
    check_cxx_compiler_flag("-Werror -fno-semantic-interposition"
        HAS_NO_SEMANTIC_INTERPOSITION)
    if(HAS_NO_SEMANTIC_INTERPOSITION)
        target_compile_options(SHARPlib PRIVATE -fno-semantic-interposition)
    endif()

    if(CMAKE_CXX_COMPILER_ID MATCHES "Clang|IntelLLVM")
        target_compile_options(SHARPlib PRIVATE -ffp-model=precise)
    endif()
endif()

## PUBLIC: header templates and inline functions compile in the
## consumer's translation unit and must see the library's NO_QC.
if(NO_QC)
    target_compile_definitions(SHARPlib PUBLIC NO_QC)
endif()

install(TARGETS SHARPlib
    EXPORT SHARPlibTargets
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
)

install(DIRECTORY include/SHARPlib 
    DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
)

install(EXPORT SHARPlibTargets
    FILE SHARPlibTargets.cmake
    NAMESPACE SHARPlib::
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/SHARPlib
)

set(PKG_CONFIG_FILE "${CMAKE_CURRENT_BINARY_DIR}/SHARPlibConfig.cmake")
set(PKG_VER_FILE    "${CMAKE_CURRENT_BINARY_DIR}/SHARPlibConfigVersion.cmake")

write_basic_package_version_file(
    "${PKG_VER_FILE}"
    VERSION ${PROJECT_VERSION}
    COMPATIBILITY SameMajorVersion
)

configure_package_config_file(
    "${CMAKE_CURRENT_SOURCE_DIR}/cmake/SHARPlibConfig.cmake.in"
    "${PKG_CONFIG_FILE}"
    INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/SHARPlib
)

install(FILES 
    "${PKG_CONFIG_FILE}" 
    "${PKG_VER_FILE}"
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/SHARPlib
)

if("${CMAKE_SOURCE_DIR}" STREQUAL "${CMAKE_CURRENT_SOURCE_DIR}")
    enable_testing()
    add_subdirectory(tests/unit)
    add_subdirectory(tests/benchmark)
endif()

if (BUILD_PYBIND)
    add_subdirectory(src/nanobind)
endif()
