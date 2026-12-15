# Serialize memory-heavy translation units across participating targets.
# Call alongside target_sources(), e.g. acts_mark_heavy_sources(MyTarget a.cpp b.cpp).
function(acts_mark_heavy_sources target)
    if(CMAKE_VERSION VERSION_LESS 4.2 OR NOT CMAKE_GENERATOR MATCHES "^Ninja")
        return()
    endif()

    get_property(pools GLOBAL PROPERTY JOB_POOLS)
    if(NOT pools)
        # CMake uses this variable as its default until JOB_POOLS is set.
        set(pools ${CMAKE_JOB_POOLS})
    endif()
    if(NOT "acts_heavy_compile=1" IN_LIST pools)
        list(APPEND pools acts_heavy_compile=1)
        set_property(GLOBAL PROPERTY JOB_POOLS "${pools}")
    endif()

    set_property(
        SOURCE ${ARGN} TARGET_DIRECTORY ${target}
        PROPERTY JOB_POOL_COMPILE acts_heavy_compile
    )
endfunction()

# This function creates a library with Acts namespace support
# It takes the library name without the "Acts" prefix and creates:
# 1. A direct CMake target named "Acts${library_name}"
# 2. An ALIAS target named "Acts::${library_name}"
function(acts_add_library library_name)
    set(options "")
    set(oneValueArgs ACTS_INCLUDE_FOLDER)
    set(multiValueArgs "")
    cmake_parse_arguments(
        PARSE_ARGV 1
        lib_args
        "${options}"
        "${oneValueArgs}"
        "${multiValueArgs}"
    )

    set(full_target_name "Acts${library_name}")

    # Forward all arguments except the first (library_name) to add_library
    add_library(${full_target_name} ${lib_args_UNPARSED_ARGUMENTS})

    # Create alias target with Acts:: namespace
    add_library(Acts::${library_name} ALIAS ${full_target_name})

    set_target_properties(
        ${full_target_name}
        PROPERTIES EXPORT_NAME Acts::${library_name}
    )

    install(
        TARGETS ${full_target_name}
        EXPORT ${full_target_name}Targets
        LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
    )

    if(lib_args_ACTS_INCLUDE_FOLDER)
        install(
            DIRECTORY ${lib_args_ACTS_INCLUDE_FOLDER}
            DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
        )
    endif()
endfunction()

# This function adds a helper target called Acts${target}_HEADERS which has
# generated source files that include each hedaer that was given one-by-one.
# The generated target links against the one given in `target` and therefore
# has access to all includes.
# The generated target is not included in the default build, and is only meant
# to help tools like clangd discover compiler flags.
#
# By default the helper target is named `Acts${target}_HEADERS` and links
# against `Acts::${target}`. Projects that do not follow the Acts naming
# convention (e.g. the in-tree detray) can override both with `NAME` and
# `LINK`:
#
#   acts_compile_headers(
#       core
#       NAME detray_core_HEADERS
#       LINK detray::core_array
#       GLOB include/detray/**/*.hpp
#   )
#
# Headers matching any of the regular expressions given with `EXCLUDE` are
# skipped, e.g. deprecated forwarding headers that emit a warning.
function(acts_compile_headers target)
    set(options "")
    set(oneValueArgs NAME LINK)
    set(multiValueArgs GLOB EXCLUDE)
    cmake_parse_arguments(
        PARSE_ARGV 0
        ARGS
        "${options}"
        "${oneValueArgs}"
        "${multiValueArgs}"
    )

    if(NOT ACTS_COMPILE_HEADERS)
        return()
    endif()

    if(NOT ARGS_NAME)
        set(ARGS_NAME "Acts${target}_HEADERS")
    endif()
    if(NOT ARGS_LINK)
        set(ARGS_LINK "Acts::${target}")
    endif()

    if(NOT "${ARGS_GLOB}" STREQUAL "")
        if(NOT "${_headers}" STREQUAL "")
            message(SEND_ERROR "Cannot use HEADERS and GLOB at the same time")
            return()
        endif()

        file(
            GLOB_RECURSE _headers
            RELATIVE ${CMAKE_CURRENT_SOURCE_DIR}
            ${ARGS_GLOB}
        )
    endif()

    foreach(_exclude ${ARGS_EXCLUDE})
        list(FILTER _headers EXCLUDE REGEX "${_exclude}")
    endforeach()

    if("${_headers}" STREQUAL "")
        message(SEND_ERROR "No headers specified")
        return()
    endif()

    set(_sources "")

    foreach(_file ${_headers})
        if(IS_ABSOLUTE "${_file}")
            message(SEND_ERROR "Absolute paths are not allowed: ${_file}")
            continue()
        endif()

        set(_header_file "${CMAKE_CURRENT_SOURCE_DIR}/${_file}")

        if(NOT EXISTS "${_header_file}")
            message(SEND_ERROR "File not found: ${_header_file}")
        endif()
        if(IS_DIRECTORY "${_header_file}")
            message(SEND_ERROR "Path is a directory: ${_header_file}")
        endif()

        get_filename_component(_header_file_name "${_file}" NAME)
        get_filename_component(_header_directory "${_file}" DIRECTORY)

        set(_temporary_dir "${CMAKE_CURRENT_BINARY_DIR}/${_header_directory}")

        file(MAKE_DIRECTORY "${_temporary_dir}")

        set(_temporary_path "${_temporary_dir}/${_header_file_name}.cpp")

        file(WRITE "${_temporary_path}" "#include \"${_header_file}\"")

        list(APPEND _sources "${_temporary_path}")
    endforeach()

    if(NOT TARGET ${ARGS_NAME})
        add_library(${ARGS_NAME} SHARED EXCLUDE_FROM_ALL ${_sources})
        target_link_libraries(${ARGS_NAME} PRIVATE ${ARGS_LINK})
    else()
        target_sources(${ARGS_NAME} PRIVATE ${_sources})
    endif()
endfunction()
