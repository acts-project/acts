# This file is part of the ACTS project.
#
# Copyright (C) 2016 CERN for the benefit of the ACTS project
#
# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at https://mozilla.org/MPL/2.0/.

message(STATUS "Building 'detray::detectors' component")

# Set the common C++ flags.
include(detray-compiler-options-cpp)

# Set up a detector library, which contains the different detector types that
# are currently available by default.
file(
    GLOB _detray_detector_headers
    RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}"
    "include/detray/detectors/*.hpp"
)

detray_add_library( detray_detectors detectors ${_detray_detectors_headers})
target_link_libraries(
    detray_detectors
    INTERFACE vecmem::core detray::core detray::io
)

unset(_detray_detector_headers)

# Compile all headers one-by-one.
detray_compile_headers(
    detectors
    detray::detectors
    "include/detray/detectors/*.hpp"
    "include/detray/detectors/**/*.hpp"
)
if(TARGET detray_detectors_HEADERS)
    # The detector headers need an algebra plugin to compile.
    target_link_libraries(
        detray_detectors_HEADERS
        PRIVATE detray::core_array detray::io_array
    )
endif()

# Shipped detectors: The telescope metadata header is hand-written, the others
# are generated from codegen/detray_metadata/configurations.
set(_detray_shipped_detectors
    default
    odd
    telescope
    toy
    wire_chamber
)

# The requested detector types (DETRAY_SUPPORTED_DETECTORS): Every entry is a
# shipped detector (<name>_detector) or the metadata configuration of an
# external detector (/path/to/<name>_detector.py:configure). The ACTS Detray
# plugin needs the default and ODD detectors and the detray tests and tools need
# all shipped detectors. Empty and repeated list elements are dropped.
set(_detray_requested ${DETRAY_SUPPORTED_DETECTORS})
list(REMOVE_DUPLICATES _detray_requested)
set(_detray_entries ${_detray_requested} ${_detray_acts_detectors})
if(
    DETRAY_BUILD_TEST_UTILS
    OR DETRAY_BUILD_BENCHMARKS
    OR DETRAY_BUILD_PYTHON_BINDINGS
)
    foreach(_name IN LISTS _detray_shipped_detectors)
        list(APPEND _detray_entries "${_name}_detector")
    endforeach()
endif()

# Generate the metadata headers and the detector type definitions. The
# requested detector types are listed first in _detray_entries.
list(LENGTH _detray_requested _detray_n_requested)
set(_detray_index 0)
set(_detray_detectors "")
set(_detray_supported "")
set(DETRAY_METADATA_INCLUDES "")
set(DETRAY_DETECTOR_TYPES "")
foreach(_entry IN LISTS _detray_entries)
    set(_requested FALSE)
    if(_detray_index LESS _detray_n_requested)
        set(_requested TRUE)
    endif()
    math(EXPR _detray_index "${_detray_index} + 1")
    set(_external FALSE)
    if(_entry MATCHES "^(.+\\.py):[A-Za-z_][A-Za-z0-9_]*$")
        set(_external TRUE)
        get_filename_component(_name "${CMAKE_MATCH_1}" NAME_WE)
    else()
        set(_name "${_entry}")
    endif()
    string(REGEX REPLACE "_detector$" "" _name "${_name}")
    if(_requested AND NOT "${_name}_detector" IN_LIST _detray_supported)
        list(APPEND _detray_supported "${_name}_detector")
    endif()
    if(_name IN_LIST _detray_detectors)
        if(_external)
            message(
                FATAL_ERROR
                "DETRAY_SUPPORTED_DETECTORS: Detector type '${_name}_detector' "
                "is defined more than once ('${_entry}')"
            )
        endif()
        continue()
    endif()
    if(_external AND NOT _name IN_LIST _detray_shipped_detectors)
        detray_add_metadata_header(detray_detectors "${_entry}")
    elseif(NOT _external AND _name IN_LIST _detray_shipped_detectors)
        # The telescope metadata header is hand-written
        if(NOT _name STREQUAL "telescope")
            detray_add_metadata_header(detray_detectors "${_name}")
        endif()
    else()
        string(REPLACE ";" ", " _shipped "${_detray_shipped_detectors}")
        message(
            FATAL_ERROR
            "DETRAY_SUPPORTED_DETECTORS: Invalid entry '${_entry}'. Use a "
            "shipped detector (<name>_detector with name: ${_shipped}) or a "
            "metadata configuration with a new name "
            "(/path/to/<name>_detector.py:configure)."
        )
    endif()
    list(APPEND _detray_detectors "${_name}")

    set(_metadata "${_name}_metadata<algebra_type>")
    if(_name STREQUAL "telescope")
        set(_metadata "telescope_metadata<algebra_type, rectangle2D>")
    endif()
    string(
        APPEND DETRAY_METADATA_INCLUDES
        "#include \"detray/detectors/${_name}_metadata.hpp\"\n"
    )
    string(
        APPEND DETRAY_DETECTOR_TYPES
        "using ${_name}_detector = host::detector<${_metadata}>;\n"
    )
endforeach()
string(REPLACE ";" ", " _detray_detector_names "${_detray_detectors}")
message(STATUS "Building detray detector types: ${_detray_detector_names}")
string(REPLACE ";" ", " DETRAY_SUPPORTED_DETECTOR_TYPES "${_detray_supported}")

# Publish the names of all detector types and of the requested detector types
# (<name>_detector), so that dependent projects (e.g. traccc) can use them.
set_property(GLOBAL PROPERTY DETRAY_DETECTORS ${_detray_detectors})
set_property(
    GLOBAL
    PROPERTY DETRAY_SUPPORTED_DETECTOR_TYPES ${_detray_supported}
)

set(_detray_types_dir "${CMAKE_CURRENT_BINARY_DIR}/detector_types/include")
foreach(DETRAY_PLUGIN IN LISTS DETRAY_ALGEBRA_PLUGINS)
    string(TOUPPER "${DETRAY_PLUGIN}" DETRAY_PLUGIN_DEFINE)
    configure_file(
        "${CMAKE_CURRENT_SOURCE_DIR}/include/detray/detectors/detector_types.hpp.in"
        "${_detray_types_dir}/detray/detectors/${DETRAY_PLUGIN}/detector_types.hpp"
        @ONLY
    )
endforeach()
target_include_directories(
    detray_detectors
    INTERFACE $<BUILD_INTERFACE:${_detray_types_dir}>
)
install(
    DIRECTORY "${_detray_types_dir}/"
    DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}"
)

unset(_detray_types_dir)
unset(_detray_detector_names)
unset(_detray_entries)
unset(_detray_requested)
unset(_detray_index)
unset(_detray_n_requested)
unset(_detray_supported)
unset(_detray_detectors)
unset(_detray_shipped_detectors)
