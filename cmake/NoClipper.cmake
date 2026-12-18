# CamClip v1. SPDX-License-Identifier: MIT
#
# Clipper2 is a test oracle on flattened geometry and nothing else.
# camclip_no_clipper(root) looks at every file under root/include and root/src and stops with
# an error if one mentions "clipper", in any letter case:
#
#   - in its name or the name of a directory it is in;
#   - on a line of its text;
#   - across a line continuation (a backslash at the end of a line inside the word);
#   - in a file stored in a 16-bit or 32-bit encoding, of either byte order.
#
# The last two are found in the bytes of the file, so they do not depend on how the file would
# be decoded. What a check of the text cannot see is a name put together by the preprocessor
# (token pasting, a macro per letter); the build would then still fail to find the header,
# because no target of the library has the oracle's include directory.
#
# CMakeLists.txt includes this file and calls the function at configure time. The file also
# runs as a script, which is how the build re-checks the tree on every build:
#
#   cmake -DCAMCLIP_ROOT=<source tree> -P cmake/NoClipper.cmake

# The word as a regular expression over the hexadecimal dump of a file. Each letter is a unit
# of `width` bytes holding the upper-case or lower-case code, padded with zero bytes after it
# (little endian) or before it; between two letters any number of line continuations
# (backslash, optional carriage return, line feed, in the same units) may stand.
#
# The pattern has one group per gap between letters (6) and none per letter: a letter is a
# character class over the lower-case hex digits file(READ ... HEX) writes. Older CMake (3.22)
# allows only 9 groups in an expression; one group per letter and two per gap made 19.
function(camclip_no_clipper_pattern out width big_endian)
    math(EXPR pad_count "${width} - 1")
    string(REPEAT "00" ${pad_count} pad)
    set(before "")
    set(after "${pad}")
    if(big_endian)
        set(before "${pad}")
        set(after "")
    endif()
    set(bs "${before}5c${after}")
    set(cr "${before}0d${after}")
    set(lf "${before}0a${after}")
    set(continuation "(${bs}${lf}|${bs}${cr}${lf})*")
    set(pattern "")
    # c l i p p e r
    foreach(letter "[46]3" "[46]c" "[46]9" "[57]0" "[57]0" "[46]5" "[57]2")
        if(pattern)
            string(APPEND pattern "${continuation}")
        endif()
        string(APPEND pattern "${before}${letter}${after}")
    endforeach()
    set(${out} "${pattern}" PARENT_SCOPE)
endfunction()

function(camclip_no_clipper root)
    camclip_no_clipper_pattern(bytes8 1 FALSE)
    camclip_no_clipper_pattern(bytes16le 2 FALSE)
    camclip_no_clipper_pattern(bytes16be 2 TRUE)
    camclip_no_clipper_pattern(bytes32le 4 FALSE)
    camclip_no_clipper_pattern(bytes32be 4 TRUE)

    file(GLOB_RECURSE files LIST_DIRECTORIES false "${root}/include/*" "${root}/src/*")
    set(found "")
    foreach(f IN LISTS files)
        file(RELATIVE_PATH rel "${root}" "${f}")
        if(rel MATCHES "[Cc][Ll][Ii][Pp][Pp][Ee][Rr]")
            string(APPEND found "\n  ${rel}: the name of the file")
            continue()
        endif()
        file(STRINGS "${f}" hits REGEX "[Cc][Ll][Ii][Pp][Pp][Ee][Rr]" LIMIT_COUNT 1)
        if(hits)
            string(STRIP "${hits}" line)
            string(APPEND found "\n  ${rel}: ${line}")
            continue()
        endif()
        file(READ "${f}" hex HEX)
        if(hex MATCHES "${bytes8}")
            string(APPEND found "\n  ${rel}: in the bytes of the file, split by a line continuation")
        elseif(hex MATCHES "${bytes16le}" OR hex MATCHES "${bytes16be}")
            string(APPEND found "\n  ${rel}: in a 16-bit encoding")
        elseif(hex MATCHES "${bytes32le}" OR hex MATCHES "${bytes32be}")
            string(APPEND found "\n  ${rel}: in a 32-bit encoding")
        endif()
    endforeach()
    if(found)
        message(FATAL_ERROR
            "CamClip must not include, link or mention Clipper2 under include/ or src/. "
            "It is compiled into tests/diff and tests/support/clipper_oracle.* only.${found}")
    endif()
endfunction()

if(CMAKE_SCRIPT_MODE_FILE AND CMAKE_SCRIPT_MODE_FILE STREQUAL CMAKE_CURRENT_LIST_FILE)
    if(NOT CAMCLIP_ROOT)
        message(FATAL_ERROR "NoClipper.cmake: pass -DCAMCLIP_ROOT=<source tree>")
    endif()
    camclip_no_clipper("${CAMCLIP_ROOT}")
endif()
