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

# Generate the metadata headers. Only hand-written headers (telescope) live in
# the source tree; the shipped detector configurations in
# codegen/detray_metadata/configurations are always generated.
set(_detray_shipped_metadata default odd toy wire_chamber)
foreach(_name IN LISTS _detray_shipped_metadata)
    detray_add_metadata_header(detray_detectors "${_name}")
endforeach()

# DETRAY_GENERATE_METADATA only adds external configurations.
foreach(_configuration IN LISTS DETRAY_GENERATE_METADATA)
    string(REGEX REPLACE "_metadata$" "" _name "${_configuration}")
    if(_name IN_LIST _detray_shipped_metadata)
        message(
            DEPRECATION
            "DETRAY_GENERATE_METADATA: '${_configuration}' is always generated, "
            "remove it from the list"
        )
        continue()
    endif()
    detray_add_metadata_header(detray_detectors "${_configuration}")
endforeach()

# Generate the detector types for every enabled algebra plugin as
# detray/detectors/<plugin>/detector_types.hpp, in the namespace
# detray::detectors::<plugin>.
get_property(_detray_external_metadata GLOBAL PROPERTY DETRAY_EXTERNAL_METADATA)
set(DETRAY_METADATA_INCLUDES "")
set(DETRAY_DETECTOR_TYPES "")
foreach(_name IN LISTS _detray_shipped_metadata _detray_external_metadata)
    string(
        APPEND DETRAY_METADATA_INCLUDES
        "#include \"detray/detectors/${_name}_metadata.hpp\"\n"
    )
    string(
        APPEND DETRAY_DETECTOR_TYPES
        "using ${_name}_detector = host::detector<${_name}_metadata<algebra_type>>;\n"
    )
endforeach()

set(_detray_types_dir "${CMAKE_CURRENT_BINARY_DIR}/detector_types/include")
foreach(
    DETRAY_PLUGIN
    array
    eigen
    fastor
    smatrix
    vc_aos
    vc_soa
)
    string(TOUPPER "${DETRAY_PLUGIN}" DETRAY_PLUGIN_DEFINE)
    if(NOT DETRAY_${DETRAY_PLUGIN_DEFINE}_PLUGIN)
        continue()
    endif()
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
unset(_detray_external_metadata)
unset(_detray_shipped_metadata)
