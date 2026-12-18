# Generates a header defining MIFIT_VERSION.
#
# Usage: cmake -DSOURCE_DIR=<src> -DOUTPUT_FILE=<header>
#              [-DMIFIT_VERSION_OVERRIDE=<version>] -P UpdateVersion.cmake
#
# Priority: explicit override, `git describe`, git-archive substitution file
# (GitHub ZIP/tarball), then the hardcoded fallback.

set(MIFIT_VERSION_FALLBACK "2026.12")
set(MIFIT_RESOLVED "")

if(NOT "${MIFIT_VERSION_OVERRIDE}" STREQUAL "")
    set(MIFIT_RESOLVED "${MIFIT_VERSION_OVERRIDE}")
endif()

if("${MIFIT_RESOLVED}" STREQUAL "")
    find_package(Git QUIET)
    if(GIT_FOUND)
        execute_process(
            COMMAND ${GIT_EXECUTABLE} describe --tags --always --dirty
            WORKING_DIRECTORY ${SOURCE_DIR}
            OUTPUT_VARIABLE GIT_DESCRIBE
            OUTPUT_STRIP_TRAILING_WHITESPACE
            ERROR_QUIET
            RESULT_VARIABLE GIT_RESULT)
        if(GIT_RESULT EQUAL 0 AND NOT "${GIT_DESCRIBE}" STREQUAL "")
            string(REGEX REPLACE "^v" "" MIFIT_RESOLVED "${GIT_DESCRIBE}")
        endif()
    endif()
endif()

if("${MIFIT_RESOLVED}" STREQUAL "")
    set(ARCHIVE_FILE "${SOURCE_DIR}/cmake/git_archive_version.txt")
    if(EXISTS "${ARCHIVE_FILE}")
        file(STRINGS "${ARCHIVE_FILE}" ARCHIVE_LINES)
        set(ARCHIVE_DESCRIBE "")
        set(ARCHIVE_HASH "")
        foreach(line IN LISTS ARCHIVE_LINES)
            if(line MATCHES "^describe=(.*)$")
                set(ARCHIVE_DESCRIBE "${CMAKE_MATCH_1}")
            elseif(line MATCHES "^hash=(.*)$")
                set(ARCHIVE_HASH "${CMAKE_MATCH_1}")
            endif()
        endforeach()
        string(STRIP "${ARCHIVE_DESCRIBE}" ARCHIVE_DESCRIBE)
        string(STRIP "${ARCHIVE_HASH}" ARCHIVE_HASH)
        if(NOT "${ARCHIVE_DESCRIBE}" STREQUAL "" AND NOT ARCHIVE_DESCRIBE MATCHES "^\\$Format:")
            string(REGEX REPLACE "^v" "" MIFIT_RESOLVED "${ARCHIVE_DESCRIBE}")
        elseif(NOT "${ARCHIVE_HASH}" STREQUAL "" AND NOT ARCHIVE_HASH MATCHES "^\\$Format:")
            set(MIFIT_RESOLVED "${ARCHIVE_HASH}")
        endif()
    endif()
endif()

if("${MIFIT_RESOLVED}" STREQUAL "")
    set(MIFIT_RESOLVED "${MIFIT_VERSION_FALLBACK}")
endif()

get_filename_component(OUTPUT_DIR "${OUTPUT_FILE}" DIRECTORY)
file(MAKE_DIRECTORY "${OUTPUT_DIR}")
set(TMP_FILE "${OUTPUT_FILE}.tmp")
file(WRITE "${TMP_FILE}" "#pragma once\n#define MIFIT_VERSION \"${MIFIT_RESOLVED}\"\n")
execute_process(COMMAND ${CMAKE_COMMAND} -E copy_if_different "${TMP_FILE}" "${OUTPUT_FILE}")
file(REMOVE "${TMP_FILE}")
