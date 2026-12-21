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


nanobind_add_module(calc LTO calc.cpp)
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

## calc's LTO only reaches into SHARPlib if SHARPlib is compiled with
## it too. Plain library builds leave the choice to the consumer.
include(CheckIPOSupported)
check_ipo_supported(RESULT HAS_IPO)
if(HAS_IPO)
    set_target_properties(SHARPlib PROPERTIES
        INTERPROCEDURAL_OPTIMIZATION_RELEASE ON
        INTERPROCEDURAL_OPTIMIZATION_MINSIZEREL ON
    )
else()
    message(STATUS "LTO is not supported, building SHARPlib without it")
endif()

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

install(TARGETS calc DESTINATION nwsspc/sharp)

install(
    DIRECTORY "${CMAKE_SOURCE_DIR}/src/nanobind/nwsspc/sharp/"
    DESTINATION "nwsspc/sharp"
    FILES_MATCHING
        PATTERN "*.pyi"
        PATTERN "py.typed"
)
