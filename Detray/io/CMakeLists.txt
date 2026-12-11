# This file is part of the ACTS project.
#
# Copyright (C) 2016 CERN for the benefit of the ACTS project
#
# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at https://mozilla.org/MPL/2.0/.

# Let the user know what's happening.
message(STATUS "Building 'detray::io' component")

# Set up the I/O utils library.
file(
    GLOB _detray_io_utils_public_headers
    RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}"
    "include/detray/io/utils/*.hpp"
)
detray_add_library( detray_io_utils io_utils
   ${_detray_io_utils_public_headers}
)

# Set up the core I/O library.
file(
    GLOB _detray_io_public_headers
    RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}"
    "include/detray/io/backend/*.hpp"
    "include/detray/io/backend/detail/*.hpp"
    "include/detray/io/frontend/*.hpp"
    "include/detray/io/frontend/detail/*.hpp"
    "include/detray/io/frontend/impl/*.hpp"
    "include/detray/io/json/*.hpp"
    "include/detray/io/json/detail/*.hpp"
)
detray_add_library( detray_io io
   ${_detray_io_public_headers}
)
target_link_libraries(
    detray_io
    INTERFACE
        nlohmann_json::nlohmann_json
        vecmem::core
        detray::core
        detray::io_utils
)

# Set up libraries using particular algebra plugins.
detray_add_library(detray_io_array io_array)
target_link_libraries(
    detray_io_array
    INTERFACE detray::io detray::algebra_array
)

if(DETRAY_EIGEN_PLUGIN)
    detray_add_library(detray_io_eigen io_eigen)
    target_link_libraries(
        detray_io_eigen
        INTERFACE detray::io detray::algebra_eigen
    )
endif()

if(DETRAY_SMATRIX_PLUGIN)
    detray_add_library(detray_io_smatrix io_smatrix)
    target_link_libraries(
        detray_io_smatrix
        INTERFACE detray::io detray::algebra_smatrix
    )
endif()

if(DETRAY_VC_AOS_PLUGIN)
    detray_add_library(detray_io_vc_aos io_vc_aos)
    target_link_libraries(
        detray_io_vc_aos
        INTERFACE detray::io detray::algebra_vc_aos
    )
endif()

# Set up the compiled detector readers for the detray detector types, as
# detray::io_detectors_<plugin> for every enabled algebra plugin with an io
# library: One translation unit per detector type, so that the expensive
# reader code is compiled in parallel and only once.
include(detray-compiler-options-cpp)
get_property(_detray_detectors GLOBAL PROPERTY DETRAY_DETECTORS)
foreach(DETRAY_PLUGIN IN LISTS DETRAY_ALGEBRA_PLUGINS)
    if(NOT TARGET detray_io_${DETRAY_PLUGIN})
        continue()
    endif()

    set(_detray_reader_sources "")
    foreach(_name IN LISTS _detray_detectors)
        set(DETRAY_DETECTOR_TYPE "${_name}_detector")
        set(_source
            "${CMAKE_CURRENT_BINARY_DIR}/src/${DETRAY_PLUGIN}/read_${_name}_detector.cpp"
        )
        configure_file(
            "${CMAKE_CURRENT_SOURCE_DIR}/src/read_any_detector.cpp.in"
            "${_source}"
            @ONLY
        )
        list(APPEND _detray_reader_sources "${_source}")
    endforeach()

    set(_target detray_io_detectors_${DETRAY_PLUGIN})
    add_library(${_target} ${_detray_reader_sources})
    target_link_libraries(
        ${_target}
        PUBLIC detray::io_${DETRAY_PLUGIN} detray::detectors
    )
    set_target_properties(
        ${_target}
        PROPERTIES
            EXPORT_NAME io_detectors_${DETRAY_PLUGIN}
            POSITION_INDEPENDENT_CODE ON
    )
    add_library(detray::io_detectors_${DETRAY_PLUGIN} ALIAS ${_target})
    install(
        TARGETS ${_target}
        EXPORT detray-exports
        LIBRARY DESTINATION "${CMAKE_INSTALL_LIBDIR}"
        ARCHIVE DESTINATION "${CMAKE_INSTALL_LIBDIR}"
        RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}"
    )
endforeach()
unset(_target)
unset(_detray_detectors)
unset(_detray_reader_sources)

# Set up the csv data I/O library.
file(
    GLOB _detray_csv_io_public_headers
    RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}"
    "include/detray/io/csv/*.hpp"
)
detray_add_library( detray_csv_io csv_io
   ${_detray_csv_io_public_headers}
)
target_link_libraries(detray_csv_io INTERFACE detray::io_utils)

# Compile all headers (including the ones under detail/) one-by-one, against
# std::array only, for the reason given in core/CMakeLists.txt.
detray_compile_headers(
    io_array
    detray::io_array
    "include/detray/io/*.hpp"
    "include/detray/io/**/*.hpp"
)

# Clean up.
unset(_detray_io_public_headers)
