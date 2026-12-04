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
# are generated from codegen/detray_metadata/configurations. All shipped
# metadata headers are always generated.
set(_detray_shipped_detectors
    default
    odd
    telescope
    toy
    wire_chamber
)
foreach(_name IN LISTS _detray_shipped_detectors)
    if(NOT _name STREQUAL "telescope")
        detray_add_metadata_header(detray_detectors "${_name}")
    endif()
endforeach()

# The requested detector types (DETRAY_SUPPORTED_DETECTORS): Every entry is a
# shipped detector (<name>_detector) or the metadata configuration of an
# external detector (/path/to/<name>_detector.py:configure).
set(_detray_entries ${DETRAY_SUPPORTED_DETECTORS})
list(REMOVE_DUPLICATES _detray_entries)
set(_detray_supported "")
foreach(_entry IN LISTS _detray_entries)
    detray_parse_detector_entry("${_entry}" _name _external)
    if(_external)
        if(
            _name IN_LIST _detray_shipped_detectors
            OR _name IN_LIST _detray_supported
        )
            message(
                FATAL_ERROR
                "DETRAY_SUPPORTED_DETECTORS: Detector type '${_name}_detector' "
                "is defined more than once ('${_entry}')"
            )
        endif()
        detray_add_metadata_header(detray_detectors "${_entry}")
    elseif(NOT _name IN_LIST _detray_shipped_detectors)
        string(REPLACE ";" ", " _shipped "${_detray_shipped_detectors}")
        message(
            FATAL_ERROR
            "DETRAY_SUPPORTED_DETECTORS: Invalid entry '${_entry}'. Use a "
            "shipped detector (<name>_detector with name: ${_shipped}) or a "
            "metadata configuration with a new name "
            "(/path/to/<name>_detector.py:configure)."
        )
    endif()
    list(APPEND _detray_supported "${_name}")
endforeach()
list(REMOVE_DUPLICATES _detray_supported)

# The detector types to build: The detray tests and tools need all shipped
# detectors in addition to the requested ones.
set(_detray_detectors ${_detray_supported})
if(
    DETRAY_BUILD_TEST_UTILS
    OR DETRAY_BUILD_BENCHMARKS
    OR DETRAY_BUILD_PYTHON_BINDINGS
)
    list(APPEND _detray_detectors ${_detray_shipped_detectors})
    list(REMOVE_DUPLICATES _detray_detectors)
endif()
string(REPLACE ";" ", " _detray_detector_names "${_detray_detectors}")
message(STATUS "Building detray detector types: ${_detray_detector_names}")

# Publish the names of all detector types and of the requested detector types
# (<name>_detector), so that dependent projects (e.g. traccc) can use them.
list(TRANSFORM _detray_supported APPEND "_detector")
set_property(GLOBAL PROPERTY DETRAY_DETECTORS ${_detray_detectors})
set_property(
    GLOBAL
    PROPERTY DETRAY_SUPPORTED_DETECTOR_TYPES ${_detray_supported}
)

# Fill the detector type definitions into detector_types.hpp.in
set(_detray_metadata_includes "")
set(_detray_detector_types "")
foreach(_name IN LISTS _detray_detectors)
    set(_metadata "${_name}_metadata<algebra_type>")
    if(_name STREQUAL "telescope")
        set(_metadata "telescope_metadata<algebra_type, rectangle2D>")
    endif()
    string(
        APPEND _detray_metadata_includes
        "#include \"detray/detectors/${_name}_metadata.hpp\"\n"
    )
    string(
        APPEND _detray_detector_types
        "using ${_name}_detector = host::detector<${_metadata}>;\n"
    )
endforeach()
string(REPLACE ";" ", " _detray_supported_types "${_detray_supported}")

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
unset(_detray_supported_types)
unset(_detray_detector_types)
unset(_detray_metadata_includes)
unset(_detray_detector_names)
unset(_detray_detectors)
unset(_detray_supported)
unset(_detray_entries)
unset(_detray_shipped_detectors)
