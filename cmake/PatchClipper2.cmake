# CamClip v1. SPDX-License-Identifier: MIT
#
# The patch step of the Clipper2 oracle (CAMCLIP_FETCH_CLIPPER2): applies
# tests/diff/clipper2-2.0.1.patch to the downloaded release with git apply, then checks the result.
#
#   cmake -DGIT=<git> -DPATCH=<patch file> -DSRC=<Clipper2 source tree> -P cmake/PatchClipper2.cmake
#
# The download sits inside the build tree, which may itself lie inside a Git work tree (the
# CamClip clone). There git apply would take the paths of the patch as relative to the top of
# that work tree and skip them without an error, so the search for a repository stops at the
# download (GIT_CEILING_DIRECTORIES).

foreach(v GIT PATCH SRC)
    if(NOT ${v})
        message(FATAL_ERROR "PatchClipper2.cmake: -D${v}= is missing")
    endif()
endforeach()

set(core "${SRC}/CPP/Clipper2Lib/include/clipper2/clipper.core.h")
if(NOT EXISTS "${core}")
    message(FATAL_ERROR "PatchClipper2.cmake: ${core} not found; is ${SRC} Clipper2 2.0.1?")
endif()

file(READ "${core}" text)
if(text MATCHES "is_floating_point_v<T>")
    message(STATUS "Clipper2: already patched")
    return()
endif()

get_filename_component(parent "${SRC}" DIRECTORY)
set(ENV{GIT_CEILING_DIRECTORIES} "${parent}")
execute_process(COMMAND "${GIT}" apply --verbose --whitespace=nowarn "${PATCH}"
                WORKING_DIRECTORY "${SRC}"
                RESULT_VARIABLE rc OUTPUT_VARIABLE out ERROR_VARIABLE err)
if(NOT rc EQUAL 0)
    message(FATAL_ERROR "PatchClipper2.cmake: git apply failed (${rc}):\n${out}${err}")
endif()

file(READ "${core}" text)
if(NOT text MATCHES "is_floating_point_v<T>")
    message(FATAL_ERROR "PatchClipper2.cmake: git apply left ${core} unchanged:\n${out}${err}")
endif()
message(STATUS "Clipper2: tests/diff/clipper2-2.0.1.patch applied")
