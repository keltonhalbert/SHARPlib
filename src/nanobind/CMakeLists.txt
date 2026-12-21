add_custom_target(pybind)

if (CMAKE_VERSION VERSION_LESS 3.18)
  set(DEV_MODULE Development)
else()
  set(DEV_MODULE Development.Module)
endif()

## Bring in the Python headers for the pybind11 bindings
find_package(Python 3.10 COMPONENTS Interpreter ${DEV_MODULE} REQUIRED)

if (NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Choose the type of build." FORCE)
  set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS "Debug" "Release" "MinSizeRel" "RelWithDebInfo")
endif()

add_subdirectory(nanobind)

include_directories(${Python3_INCLUDE_DIRS})
include_directories(${CMAKE_SOURCE_DIR}/include)
include_directories(${CMAKE_SOURCE_DIR}/external/fmt/include)
include_directories("${CMAKE_BINARY_DIR}/include")


## Build for speed rather than nanobind's default -Os. LTO comes from the
## top-level CMakeLists, not nanobind's LTO option, so SHARPlib gets it too.
nanobind_add_module(calc NOMINSIZE calc.cpp)
target_link_libraries(calc PRIVATE SHARPlib)
target_compile_definitions(calc PRIVATE FMT_HEADER_ONLY)
if (MSVC) # For MSVC (cl) compiler
    # Add compile options for MSVC
    target_compile_options(calc PRIVATE
        /utf-8        # Set source and execution character set to UTF-8
    )
endif()
set_target_properties(calc PROPERTIES
    LIBRARY_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/$<CONFIG>/nwsspc/sharp"
)

## After LTO inlining at -O3, GCC cannot bound fmt's backwards digit
## writes and warns falsely; fmt suppresses the same warning elsewhere.
target_link_options(calc PRIVATE
    $<$<CXX_COMPILER_ID:GNU>:-Wno-stringop-overflow>
)

if(NOT DEFINED ENV{CONDA_BUILD})
    nanobind_add_stub(
        calc_stub
        RECURSIVE
        MODULE nwsspc.sharp.calc
        OUTPUT 
            __init__.pyi 
            interp.pyi 
            layer.pyi
            params.pyi 
            parcel.pyi
            thermo.pyi
            winds.pyi
        OUTPUT_PATH "${CMAKE_SOURCE_DIR}/src/nanobind/nwsspc/sharp"
        PYTHON_PATH "$<TARGET_FILE_DIR:calc>/../../"
        MARKER_FILE "${CMAKE_SOURCE_DIR}/src/nanobind/nwsspc/sharp/py.typed"
        DEPENDS calc
    )
endif()

## The wheel installs only this component, which leaves out the C++ library
install(TARGETS calc DESTINATION nwsspc/sharp COMPONENT python)

install(
    DIRECTORY "${CMAKE_SOURCE_DIR}/src/nanobind/nwsspc/sharp/"
    DESTINATION "nwsspc/sharp"
    COMPONENT python
    FILES_MATCHING
        PATTERN "*.pyi"
        PATTERN "py.typed"
)
