# CamClip v1. SPDX-License-Identifier: MIT
#
# The check "the configure step fires on a planted include", as a CTest entry.
#
# It copies the build files, include/ and src/ into a scratch directory inside the build
# tree and runs the real configure step on the copy four times:
#
#   1. as it is                                   must configure
#   2. with src/core/planted.cpp including the oracle's header     must fail and name the file
#   3. with include/camclip/planted.h mentioning it in a comment   must fail and name the file
#   4. with both removed                          must configure again
#
# and then runs the check as the build runs it (cmake -P cmake/NoClipper.cmake) on the copy:
#
#   5. clean                                                       must pass
#   6. an include whose file name is split by a line continuation  must fail and name the file
#   7. the name split three times, with LF and with CR LF line ends   must fail and name the file
#   8. a file in UTF-16, little endian, that mentions the oracle   must fail and name the file
#   9. the same in big endian, and in UTF-16 with a byte order mark   must fail and name the file
#  10. an empty file that is only named after the oracle           must fail and name the file
#  11. a directory named after it                                  must fail and name the file
#  12. words that only resemble it ("clip per", "clipped", "CLIP")  must pass
#  13. everything removed                                          must pass
#
# The files of 7 to 9 are kept in tests/data/noclipper: CMake writes text with the line ends
# of the platform and cannot write a zero byte.
#
#   cmake -DSRC=<source tree> -DWORK=<scratch dir> -DGEN=<generator> -DCXX=<compiler>
#         [-DMAKE=<make program>] -P cmake/NoClipperTest.cmake

foreach(v SRC WORK GEN CXX)
    if(NOT ${v})
        message(FATAL_ERROR "NoClipperTest.cmake: -D${v}= is missing")
    endif()
endforeach()

set(tree "${WORK}/tree")
set(build "${WORK}/build")
file(REMOVE_RECURSE "${WORK}")
file(MAKE_DIRECTORY "${tree}")
file(COPY "${SRC}/CMakeLists.txt" "${SRC}/cmake" "${SRC}/include" "${SRC}/src" DESTINATION "${tree}")

set(args -S "${tree}" -B "${build}" -G "${GEN}" "-DCMAKE_CXX_COMPILER=${CXX}"
         -DCMAKE_BUILD_TYPE=Release -DCAMCLIP_BUILD_TESTS=OFF)
if(MAKE)
    list(APPEND args "-DCMAKE_MAKE_PROGRAM=${MAKE}")
endif()

set(failures 0)

# expect: PASS or the file name that the error must name.
function(configure_step what expect)
    execute_process(COMMAND "${CMAKE_COMMAND}" ${args}
                    RESULT_VARIABLE rc OUTPUT_VARIABLE out ERROR_VARIABLE err)
    set(ok FALSE)
    if(expect STREQUAL "PASS")
        if(rc EQUAL 0)
            set(ok TRUE)
        endif()
    else()
        string(FIND "${err}" "${expect}" named)
        string(FIND "${err}" "must not include, link or mention" said)
        if(NOT rc EQUAL 0 AND NOT named EQUAL -1 AND NOT said EQUAL -1)
            set(ok TRUE)
        endif()
    endif()
    if(ok)
        message(STATUS "ok: ${what}")
    else()
        message(STATUS "FAIL: ${what} (exit code ${rc}, expected ${expect})\n${out}\n${err}")
        math(EXPR n "${failures} + 1")
        set(failures ${n} PARENT_SCOPE)
    endif()
endfunction()

configure_step("the clean tree configures" PASS)

# The text of the plants is put together here so that this file could itself be scanned.
string(CONCAT planted_include "#include \"" "Clip" "per2/clip" "per.h\"\n")
string(CONCAT planted_comment "// compare with CLIP" "PER some day\n")

file(WRITE "${tree}/src/core/planted.cpp" "${planted_include}")
configure_step("a planted include in src/ stops the configure step" "src/core/planted.cpp")
file(REMOVE "${tree}/src/core/planted.cpp")

file(WRITE "${tree}/include/camclip/planted.h" "${planted_comment}")
configure_step("a planted mention in include/ stops the configure step" "include/camclip/planted.h")
file(REMOVE "${tree}/include/camclip/planted.h")

configure_step("the tree configures again once the plants are removed" PASS)

# ---- The same check as the build step runs it, on the forms a line-by-line reading misses.

function(script_step what expect)
    execute_process(COMMAND "${CMAKE_COMMAND}" "-DCAMCLIP_ROOT=${tree}"
                            -P "${tree}/cmake/NoClipper.cmake"
                    RESULT_VARIABLE rc OUTPUT_VARIABLE out ERROR_VARIABLE err)
    set(ok FALSE)
    if(expect STREQUAL "PASS")
        if(rc EQUAL 0)
            set(ok TRUE)
        endif()
    else()
        string(FIND "${err}" "${expect}" named)
        string(FIND "${err}" "must not include, link or mention" said)
        if(NOT rc EQUAL 0 AND NOT named EQUAL -1 AND NOT said EQUAL -1)
            set(ok TRUE)
        endif()
    endif()
    if(ok)
        message(STATUS "ok: ${what}")
    else()
        message(STATUS "FAIL: ${what} (exit code ${rc}, expected ${expect})\n${out}\n${err}")
        math(EXPR n "${failures} + 1")
        set(failures ${n} PARENT_SCOPE)
    endif()
endfunction()

script_step("the build-time check passes on the clean tree" PASS)

# An include through a macro, with the file name broken by a backslash at the end of a line.
string(CONCAT planted_split "#define S(x) #x\n#include S(../../x/clip" "\\\n" "per.h)\n")
file(WRITE "${tree}/src/core/planted2.h" "${planted_split}")
script_step("a name split by a line continuation is found" "src/core/planted2.h")
file(REMOVE "${tree}/src/core/planted2.h")

set(fixtures "${SRC}/tests/data/noclipper")
foreach(fixture split_lf split_crlf utf16le utf16be utf16bom)
    if(NOT EXISTS "${fixtures}/${fixture}.txt")
        message(STATUS "FAIL: ${fixtures}/${fixture}.txt is missing")
        math(EXPR failures "${failures} + 1")
        continue()
    endif()
    file(COPY "${fixtures}/${fixture}.txt" DESTINATION "${tree}/include/camclip")
    file(RENAME "${tree}/include/camclip/${fixture}.txt" "${tree}/include/camclip/planted3.h")
    script_step("a mention in a ${fixture} file is found" "include/camclip/planted3.h")
    file(REMOVE "${tree}/include/camclip/planted3.h")
endforeach()

string(CONCAT planted_name "Clip" "per2Bridge.h")
file(WRITE "${tree}/src/core/${planted_name}" "")
script_step("an empty file named after the oracle is found" "src/core/${planted_name}")
file(REMOVE "${tree}/src/core/${planted_name}")

string(CONCAT planted_dir "third_party_clip" "per")
file(MAKE_DIRECTORY "${tree}/src/${planted_dir}")
file(WRITE "${tree}/src/${planted_dir}/bridge.h" "// nothing\n")
script_step("a file in a directory named after the oracle is found" "src/${planted_dir}/bridge.h")
file(REMOVE_RECURSE "${tree}/src/${planted_dir}")

# Not the word: a blank inside it, other words that begin like it, and a backslash that does
# not end a line.
file(WRITE "${tree}/src/core/planted5.h"
     "// clip per segment; clipped; CLIP; the clip\\per of nothing; clip\\\n\nper\n")
script_step("words that only resemble the name pass" PASS)
file(REMOVE "${tree}/src/core/planted5.h")

script_step("the build-time check passes again once the plants are removed" PASS)

if(failures GREATER 0)
    message(FATAL_ERROR "${failures} of 15 checks failed")
endif()
message(STATUS "15 checks, 0 failures")
