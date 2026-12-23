# CamClip v1. SPDX-License-Identifier: MIT
#
# From the top of the source tree, with the presets of CMakePresets.json:
#
#   cmake --preset release
#   cmake --build --preset release -j4
#   ctest --preset release
#
# or without presets:
#
#   cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
#   cmake --build build -j4
#   ctest --test-dir build -j4 -E "t_noding_long_f8|bench_offset" --output-on-failure
#
# Single-config generators (Ninja, Makefiles) and multi-config generators (Ninja Multi-Config,
# Visual Studio, Xcode) both work. The long tests are run with `ctest -C Long`; under a
# multi-config generator they use the executables of the Release configuration (or of the first
# configuration when there is no Release), which must be built first.
#
# Optional test data and oracle (cache variables; none is needed for the default suite):
#
#   CAMCLIP_DXF_DIR         the small DXF fixtures (default tests/data/dxf, in the repository)
#   CAMCLIP_SAMPLE_DIR      a folder with the large sample drawings bird1.dxf, bird2.dxf and
#                           Breakme.dxf (default empty: the tests that need them print a SKIP,
#                           the benchmark times its generated stand-in outline)
#   CAMCLIP_FETCH_CLIPPER2  ON: download Clipper2 2.0.1 at a pinned commit and apply
#                           tests/diff/clipper2-2.0.1.patch, for the differential tests (d_*)
#                           and examples/clip_vs_clipper2 (default OFF)
#   CAMCLIP_CLIPPER2_DIR    or the CPP/Clipper2Lib folder of a copy with that patch applied
#   CAMCLIP_TIMING_GATES    ON: a time over its budget fails its test (default OFF; the budgets
#                           are those of a quiet reference PC)
#   CAMCLIP_BENCH_REF_DIR   a CamClip source tree (src/, include/) to build as the reference of
#                           the A/B benchmark bench_workload_ref (default abref/main when present)
#
# The benchmark workload: ctest -C Bench -R "^bench_workload$" -V (generated inputs; see
# tools/bench_workload.cpp), compared between builds with tools/bench_compare.py.
#
# Local paths belong in a CMakeUserPresets.json (not tracked) that inherits a preset.
#
# Sources and tests are found by glob, so a new file never needs an edit here:
#
#   src/<module>/**/*.cpp          the library camclip
#   include/camclip/*.h, src/**/*.h, tests/support/*.h   each compiled alone (twice included)
#   tests/support/*.cpp            the test support library
#   tests/unit/<name>.cpp          one executable and one CTest entry <name> each; the same for
#   tests/property, tests/replay   and, linked with the oracle, tests/diff
#   tests/ccl/*.cpp                runners for captured cases, linked into tools/ccl_run
#   tools/<name>.cpp               one executable each

cmake_minimum_required(VERSION 3.20)
project(CamClip VERSION 1.4.1 LANGUAGES CXX)

# Built on its own, CamClip builds its tests and tools and treats warnings as errors. Added to
# another project with add_subdirectory(), it builds the library and nothing else, and leaves the
# project's configuration alone: no build type is forced, no cache
# entry is made, the library camclip is its only target, and its install rules are made as on its
# own (so that a project which installs and exports its own targets that link camclip can do so),
# into the project's CMAKE_INSTALL_LIBDIR and CMAKE_INSTALL_INCLUDEDIR where it sets them. Its
# switches can be given there as ordinary variables before add_subdirectory(): CAMCLIP_INSTALL
# (default ON; OFF leaves the install rules out), CAMCLIP_PARANOID (default OFF).
if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
    set(camclip_top_level ON)
else()
    set(camclip_top_level OFF)
endif()

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(camclip_top_level)
    if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
        set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
    endif()
    set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin")
    option(CAMCLIP_BUILD_TESTS "Build the test support library, the tests and the tools" ON)
    option(CAMCLIP_WERROR "Warnings are errors" ON)
    option(CAMCLIP_INSTALL "Install the library, its headers and its CMake package" ON)
    option(CAMCLIP_PARANOID "Both labellers, brute-force R1 to R4, OffsetCheck::Exact, ray-cast labels" OFF)
    # Where long double is a software format (IEEE quad on Linux arm64), the long double stages of
    # src/arr run in double (src/arr/longdouble.h); ON keeps long double
    # there, to check the bounds at its precision. No effect where long double is the x87's or a double.
    option(CAMCLIP_LD_NATIVE "Keep a software long double for the long double stages of src/arr" OFF)
    option(CAMCLIP_LD_DOUBLE "Use double for the long double stages of src/arr (checks the p = 53 form on x86)" OFF)
    set(CAMCLIP_SKIP_MODULES "" CACHE STRING
        "Directories under src/ left out of the library (for work on one stage while another is unfinished)")
else()
    set(CAMCLIP_BUILD_TESTS OFF)
    set(CAMCLIP_WERROR OFF)
    set(CAMCLIP_SKIP_MODULES "")
    if(NOT DEFINED CAMCLIP_INSTALL)
        set(CAMCLIP_INSTALL ON)
    endif()
    if(NOT DEFINED CAMCLIP_PARANOID)
        set(CAMCLIP_PARANOID OFF)
    endif()
    if(NOT DEFINED CAMCLIP_LD_NATIVE)
        set(CAMCLIP_LD_NATIVE OFF)
    endif()
    if(NOT DEFINED CAMCLIP_LD_DOUBLE)
        set(CAMCLIP_LD_DOUBLE OFF)
    endif()
endif()

if(CAMCLIP_BUILD_TESTS)
    # The timing gates (tests/support/timing.h): the budgets are times of optimised code on a quiet
    # reference PC (an Intel Core i9-14900T, MinGW g++ 13, Windows). With the option on, a time
    # over its budget fails the test there; off (the default), every time is printed against its
    # budget and the test does not fail on it. Debug and paranoid builds should leave it off.
    option(CAMCLIP_TIMING_GATES
        "Fail a test whose time is over its budget (the budgets are those of a quiet reference PC)" OFF)
    set(CAMCLIP_CLIPPER2_DIR ""
        CACHE PATH "CPP/Clipper2Lib of Clipper2 2.0.1 with tests/diff/clipper2-2.0.1.patch; test oracle only")
    option(CAMCLIP_FETCH_CLIPPER2
        "Download Clipper2 2.0.1 and apply tests/diff/clipper2-2.0.1.patch, for the differential tests" OFF)
    set(CAMCLIP_DXF_DIR "${PROJECT_SOURCE_DIR}/tests/data/dxf" CACHE PATH "The small DXF fixtures")
    set(CAMCLIP_SAMPLE_DIR "" CACHE PATH
        "Optional folder with the large sample drawings (bird1.dxf, bird2.dxf, Breakme.dxf)")
    set(CAMCLIP_TEST_REGEX "" CACHE STRING "If set, only tests whose name matches are built")
endif()

# ---- Clipper2 stays out of the library ----------------------------------------------------

# A check of the source tree for its developers: made at the top level only.
if(camclip_top_level)
    include("${CMAKE_CURRENT_SOURCE_DIR}/cmake/NoClipper.cmake")
    camclip_no_clipper("${CMAKE_CURRENT_SOURCE_DIR}")

    # The configure check sees the tree as it is at configure time. This target repeats it on
    # every build, so an include added later to an existing file is caught as well.
    add_custom_target(camclip_noclipper ALL
        COMMAND "${CMAKE_COMMAND}" "-DCAMCLIP_ROOT=${CMAKE_CURRENT_SOURCE_DIR}"
                -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/NoClipper.cmake"
        COMMENT "Checking that include/ and src/ do not mention the test oracle"
        VERBATIM)
endif()

# ---- Flags -----------------------------------------------------------

# -O2 and not -O3, no -ffast-math anywhere, no fused multiply-add.
string(REPLACE "-O3" "-O2" CMAKE_CXX_FLAGS_RELEASE "${CMAKE_CXX_FLAGS_RELEASE}")

# The warnings and the floating-point flags of the library's own sources (and, at the top level,
# of the tests and tools through the interface target camclip_flags). Added to another project,
# CamClip makes no target but the library: the flags go on it directly.
set(camclip_compile_options "")
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    set(camclip_compile_options -Wall -Wextra -Wpedantic -Wconversion -ffp-contract=off)
    if(CAMCLIP_WERROR)
        list(APPEND camclip_compile_options -Werror)
    endif()
elseif(MSVC)
    set(camclip_compile_options /W4 /fp:precise)
    if(CAMCLIP_WERROR)
        list(APPEND camclip_compile_options /WX)
    endif()
endif()
if(camclip_top_level)
    add_library(camclip_flags INTERFACE)
    target_compile_options(camclip_flags INTERFACE ${camclip_compile_options})
    if(MSVC)
        # The tests and tools read optional debug switches with std::getenv, which MSVC reports
        # as deprecated (C4996), and some include <windows.h>, whose min and max macros would
        # replace std::min and std::max. Warnings of /W4 that GCC and Clang do not give under
        # the flags above are off for them: a name that hides another (C4456, C4457; -Wshadow is
        # not on), a constant condition (C4127), and the unreachable code and division by a
        # constant zero that the optimiser finds in the checks and in Clipper2's headers (C4702,
        # C4723). The library keeps every warning of /W4.
        target_compile_definitions(camclip_flags INTERFACE _CRT_SECURE_NO_WARNINGS NOMINMAX)
        target_compile_options(camclip_flags INTERFACE /wd4456 /wd4457 /wd4127 /wd4702 /wd4723)
    endif()
endif()

# ---- The library --------------------------------------------------------------------------

set(CAMCLIP_MODULE_DIRS
    core geom measure polyline index query kernel arr boolean offset openoffset clip sweep geometry3 path3 layered sweep3 ramp3 medial)

set(CAMCLIP_SOURCES "")
foreach(module IN LISTS CAMCLIP_MODULE_DIRS)
    if(module IN_LIST CAMCLIP_SKIP_MODULES)
        message(STATUS "CamClip: src/${module} is left out (CAMCLIP_SKIP_MODULES)")
        continue()
    endif()
    file(GLOB_RECURSE module_sources CONFIGURE_DEPENDS
         "${CMAKE_CURRENT_SOURCE_DIR}/src/${module}/*.cpp")
    list(APPEND CAMCLIP_SOURCES ${module_sources})
endforeach()

add_library(camclip STATIC ${CAMCLIP_SOURCES})
add_library(camclip::camclip ALIAS camclip)
target_include_directories(camclip
    PUBLIC  "$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>" "$<INSTALL_INTERFACE:include>"
    PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src")
target_compile_features(camclip PUBLIC cxx_std_17)
# The thread-exit hook of the per-thread state (src/core/threadstate.cpp).
find_package(Threads REQUIRED)
target_link_libraries(camclip PUBLIC Threads::Threads)
target_compile_options(camclip PRIVATE ${camclip_compile_options})
if(CAMCLIP_LD_NATIVE AND CAMCLIP_LD_DOUBLE)
    message(FATAL_ERROR "CamClip: CAMCLIP_LD_NATIVE and CAMCLIP_LD_DOUBLE exclude each other")
endif()
if(CAMCLIP_LD_NATIVE)
    target_compile_definitions(camclip PUBLIC CAMCLIP_LD_NATIVE=1)
endif()
if(CAMCLIP_LD_DOUBLE)
    target_compile_definitions(camclip PUBLIC CAMCLIP_LD_DOUBLE=1)
endif()
if(CAMCLIP_PARANOID)
    target_compile_definitions(camclip PUBLIC CAMCLIP_PARANOID=1)
endif()
if(TARGET camclip_noclipper)
    add_dependencies(camclip camclip_noclipper)
endif()

# ---- Install: the library, the public headers and a CMake package (find_package(CamClip)) -----

if(CAMCLIP_INSTALL)
    # At the top level the directories of GNUInstallDirs; added to another project, that project's
    # where it has set them, else the same defaults as plain variables of this directory (GNUInstallDirs
    # would put its cache entries into the project's cache).
    if(camclip_top_level)
        include(GNUInstallDirs)
    else()
        foreach(dir LIBDIR:lib BINDIR:bin INCLUDEDIR:include DATADIR:share)
            string(REPLACE ":" ";" pair "${dir}")
            list(GET pair 0 name)
            list(GET pair 1 value)
            if(NOT DEFINED CMAKE_INSTALL_${name})
                set(CMAKE_INSTALL_${name} "${value}")
            endif()
        endforeach()
    endif()
    include(CMakePackageConfigHelpers)
    install(TARGETS camclip EXPORT CamClipTargets
            ARCHIVE DESTINATION "${CMAKE_INSTALL_LIBDIR}"
            LIBRARY DESTINATION "${CMAKE_INSTALL_LIBDIR}"
            RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}")
    install(DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/include/camclip" DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}")
    install(FILES "${CMAKE_CURRENT_SOURCE_DIR}/LICENSE" DESTINATION "${CMAKE_INSTALL_DATADIR}/camclip")
    install(EXPORT CamClipTargets NAMESPACE camclip:: DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/CamClip")
    configure_package_config_file("${CMAKE_CURRENT_SOURCE_DIR}/cmake/CamClipConfig.cmake.in"
        "${CMAKE_CURRENT_BINARY_DIR}/CamClipConfig.cmake"
        INSTALL_DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/CamClip")
    write_basic_package_version_file("${CMAKE_CURRENT_BINARY_DIR}/CamClipConfigVersion.cmake"
        VERSION ${PROJECT_VERSION} COMPATIBILITY SameMajorVersion)
    install(FILES "${CMAKE_CURRENT_BINARY_DIR}/CamClipConfig.cmake"
                  "${CMAKE_CURRENT_BINARY_DIR}/CamClipConfigVersion.cmake"
            DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/CamClip")
endif()

# ---- Every header compiles alone ----------------------------------------------------------

# One translation unit per header that includes it twice: the header must bring everything it
# needs and must be safe to include again. A check for the developers of the library: made at the
# top level only (a function is global in CMake, so it is not defined in a project that adds
# CamClip).
if(camclip_top_level)
    function(camclip_header_check target)
        set(units "")
        foreach(header IN LISTS ARGN)
            file(RELATIVE_PATH rel "${CMAKE_CURRENT_SOURCE_DIR}" "${header}")
            string(MAKE_C_IDENTIFIER "${rel}" id)
            set(unit "${CMAKE_BINARY_DIR}/header_check/${id}.cpp")
            file(CONFIGURE OUTPUT "${unit}"
                 CONTENT "#include \"${header}\"\n#include \"${header}\"\n" @ONLY)
            list(APPEND units "${unit}")
        endforeach()
        if(units)
            add_library(${target} OBJECT ${units})
            target_include_directories(${target} PRIVATE
                "${CMAKE_CURRENT_SOURCE_DIR}/include" "${CMAKE_CURRENT_SOURCE_DIR}/src")
            target_link_libraries(${target} PRIVATE camclip_flags)
            add_dependencies(camclip ${target})
        endif()
    endfunction()

    file(GLOB_RECURSE CAMCLIP_HEADERS CONFIGURE_DEPENDS
         "${CMAKE_CURRENT_SOURCE_DIR}/include/camclip/*.h"
         "${CMAKE_CURRENT_SOURCE_DIR}/src/*.h")
    foreach(module IN LISTS CAMCLIP_SKIP_MODULES)
        list(FILTER CAMCLIP_HEADERS EXCLUDE REGEX "/src/${module}/")
    endforeach()
    camclip_header_check(camclip_header_check ${CAMCLIP_HEADERS})
endif()

if(NOT CAMCLIP_BUILD_TESTS)
    return()
endif()

# ---- Test support -------------------------------------------------------------------------

enable_testing()

if(MINGW)
    # The tests run from CTest without the compiler's bin directory on the path. Release
    # executables are stripped: they carry no debug information anyway, and antivirus programs
    # have been seen to remove a freshly linked unstripped test as a suspect.
    target_link_options(camclip_flags INTERFACE -static $<$<CONFIG:Release>:-s>)
endif()

file(GLOB CAMCLIP_SUPPORT_SOURCES CONFIGURE_DEPENDS
     "${CMAKE_CURRENT_SOURCE_DIR}/tests/support/*.cpp")
list(FILTER CAMCLIP_SUPPORT_SOURCES EXCLUDE REGEX "/clipper_oracle\\.cpp$")
file(GLOB CAMCLIP_SUPPORT_HEADERS CONFIGURE_DEPENDS
     "${CMAKE_CURRENT_SOURCE_DIR}/tests/support/*.h")
camclip_header_check(camclip_support_header_check ${CAMCLIP_SUPPORT_HEADERS})

add_library(camclip_testsupport STATIC ${CAMCLIP_SUPPORT_SOURCES})
target_include_directories(camclip_testsupport PUBLIC
    "${CMAKE_CURRENT_SOURCE_DIR}/tests/support"
    "${CMAKE_CURRENT_SOURCE_DIR}/src")
target_link_libraries(camclip_testsupport PUBLIC camclip PRIVATE camclip_flags)
if(CAMCLIP_PARANOID)
    set(camclip_paranoid_value 1)
else()
    set(camclip_paranoid_value 0)
endif()
if(CAMCLIP_TIMING_GATES)
    set(camclip_timing_value 1)
else()
    set(camclip_timing_value 0)
endif()
# Only gen.cpp reads these; tests ask it (dxfDir(), sampleDir(), ...).
set_source_files_properties("${CMAKE_CURRENT_SOURCE_DIR}/tests/support/gen.cpp" PROPERTIES
    COMPILE_DEFINITIONS
    "CAMCLIP_DXF_DIR=\"${CAMCLIP_DXF_DIR}\";CAMCLIP_SAMPLE_DIR=\"${CAMCLIP_SAMPLE_DIR}\";CAMCLIP_SOURCE_DIR=\"${CMAKE_CURRENT_SOURCE_DIR}\";CAMCLIP_PARANOID=${camclip_paranoid_value};CAMCLIP_TIMING_GATES=${camclip_timing_value}")

if(NOT CAMCLIP_DXF_DIR OR NOT EXISTS "${CAMCLIP_DXF_DIR}/chaining.dxf")
    message(STATUS "CamClip: CAMCLIP_DXF_DIR (${CAMCLIP_DXF_DIR}) has no DXF fixtures; the tests that read them are skipped")
endif()
if(NOT CAMCLIP_SAMPLE_DIR)
    message(STATUS "CamClip: CAMCLIP_SAMPLE_DIR is not set; the tests on the large sample drawings are skipped")
elseif(NOT EXISTS "${CAMCLIP_SAMPLE_DIR}")
    message(STATUS "CamClip: CAMCLIP_SAMPLE_DIR (${CAMCLIP_SAMPLE_DIR}) is missing; the tests on the large sample drawings are skipped")
endif()

# ---- The Clipper2 oracle: tests/diff and tests/support/clipper_oracle.* only --------------

# Clipper2 2.0.1 (Angus Johnson, Boost Software License 1.0) with the one-line change of
# tests/diff/clipper2-2.0.1.patch (CrossProductSign takes the sign of the double cross product for
# floating point coordinates; d_locate compares point locations with it). It is a test oracle only:
# never part of the library, never installed. Either a prepared copy (CAMCLIP_CLIPPER2_DIR, the
# CPP/Clipper2Lib folder with the patch applied) or, with CAMCLIP_FETCH_CLIPPER2, the upstream
# release downloaded at a pinned commit and patched here. FETCHCONTENT_SOURCE_DIR_CAMCLIP_CLIPPER2
# points the download at a local copy of that release instead.
set(CAMCLIP_HAVE_CLIPPER2 OFF)
set(camclip_clipper2_root "")
if(CAMCLIP_CLIPPER2_DIR)
    if(EXISTS "${CAMCLIP_CLIPPER2_DIR}/include/clipper2/clipper.h")
        set(camclip_clipper2_root "${CAMCLIP_CLIPPER2_DIR}")
    else()
        message(WARNING
            "CamClip: CAMCLIP_CLIPPER2_DIR (${CAMCLIP_CLIPPER2_DIR}) has no include/clipper2/clipper.h; "
            "the differential tests in tests/diff are NOT built")
    endif()
elseif(CAMCLIP_FETCH_CLIPPER2)
    find_package(Git QUIET)
    if(NOT GIT_FOUND)
        message(FATAL_ERROR "CamClip: CAMCLIP_FETCH_CLIPPER2 needs git, to apply tests/diff/clipper2-2.0.1.patch")
    endif()
    if(POLICY CMP0135)
        cmake_policy(SET CMP0135 NEW)
    endif()
    include(FetchContent)
    # The release tag Clipper2_2.0.1 of https://github.com/PolyClipping/Clipper2 (the active home
    # of Clipper2), by its commit. SOURCE_SUBDIR names a folder without a CMakeLists.txt, so
    # nothing of Clipper2's own build is added.
    FetchContent_Declare(camclip_clipper2
        URL "https://github.com/PolyClipping/Clipper2/archive/21ebba05db8894f0c7217ad35ea518080f324946.tar.gz"
        URL_HASH SHA256=897b7ed793b6a0565f7b1d34367f2301e08d541d82aa238b5f4042b701c811dc
        PATCH_COMMAND "${CMAKE_COMMAND}" "-DGIT=${GIT_EXECUTABLE}"
                      "-DPATCH=${CMAKE_CURRENT_SOURCE_DIR}/tests/diff/clipper2-2.0.1.patch"
                      -DSRC=<SOURCE_DIR>
                      -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/PatchClipper2.cmake"
        SOURCE_SUBDIR CPP/Clipper2Lib)
    FetchContent_MakeAvailable(camclip_clipper2)
    set(camclip_clipper2_root "${camclip_clipper2_SOURCE_DIR}/CPP/Clipper2Lib")
endif()
if(camclip_clipper2_root)
    # An unpatched copy makes d_locate fail on points near an edge: say so at configure time.
    file(READ "${camclip_clipper2_root}/include/clipper2/clipper.core.h" camclip_clipper2_core)
    if(NOT camclip_clipper2_core MATCHES "is_floating_point_v<T>")
        message(WARNING "CamClip: the Clipper2 at ${camclip_clipper2_root} lacks the change of "
                        "tests/diff/clipper2-2.0.1.patch; d_locate will report mismatches")
    endif()
    unset(camclip_clipper2_core)
endif()
if(camclip_clipper2_root)
    set(CAMCLIP_HAVE_CLIPPER2 ON)
    # Compiled from where it is; objects go to this build directory, nothing is written there.
    file(GLOB CAMCLIP_CLIPPER2_SOURCES "${camclip_clipper2_root}/src/*.cpp")
    add_library(camclip_clipper2 STATIC ${CAMCLIP_CLIPPER2_SOURCES})
    target_include_directories(camclip_clipper2 SYSTEM PUBLIC "${camclip_clipper2_root}/include")
    target_compile_options(camclip_clipper2 PRIVATE $<IF:$<CXX_COMPILER_ID:MSVC>,/w,-w>)

    add_library(camclip_clipper_oracle STATIC
        "${CMAKE_CURRENT_SOURCE_DIR}/tests/support/clipper_oracle.cpp")
    target_include_directories(camclip_clipper_oracle PUBLIC
        "${CMAKE_CURRENT_SOURCE_DIR}/tests/support")
    target_link_libraries(camclip_clipper_oracle
        PUBLIC camclip camclip_clipper2 PRIVATE camclip_flags)
elseif(NOT CAMCLIP_CLIPPER2_DIR)
    message(STATUS "CamClip: no Clipper2 oracle; the differential tests (tests/diff) and "
                   "examples/clip_vs_clipper2 are not built (set CAMCLIP_FETCH_CLIPPER2=ON, or CAMCLIP_CLIPPER2_DIR)")
endif()

# ---- Tests: one executable and one CTest entry per file -----------------------------------

function(camclip_add_tests kind)
    file(GLOB test_sources CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/tests/${kind}/*.cpp")
    foreach(source IN LISTS test_sources)
        get_filename_component(name "${source}" NAME_WE)
        if(CAMCLIP_TEST_REGEX AND NOT name MATCHES "${CAMCLIP_TEST_REGEX}")
            continue()
        endif()
        add_executable(${name} "${source}")
        target_link_libraries(${name} PRIVATE ${ARGN} camclip_testsupport camclip camclip_flags)
        add_test(NAME ${name} COMMAND ${name} ${CAMCLIP_TEST_ARGS_${name}})
        set_tests_properties(${name} PROPERTIES LABELS ${kind} TIMEOUT ${CAMCLIP_TEST_TIMEOUT})
    endforeach()
endfunction()

# Every test has a timeout well above its time on a loaded machine, so that a hang is reported
# and a slow run is not. The heavy cases of the noding gates run in the long tests (label long),
# so that every default test stays well under this timeout under load.
# A Debug build runs the same tests some ten times slower and is configured with a larger one
# (-DCAMCLIP_TEST_TIMEOUT=10800).
if(NOT DEFINED CAMCLIP_TEST_TIMEOUT)
    set(CAMCLIP_TEST_TIMEOUT 900)
endif()
# A host that runs the whole suite several times slower than a desktop PC (an arm64 board at
# 25 W: about three times the time of a desktop) multiplies every timeout, the default
# tests', the long tests' and the config tests', by a whole factor (-DCAMCLIP_TEST_TIMEOUT_SCALE=4);
# no check and no time budget of a test changes. The default 1 leaves every timeout as written.
set(CAMCLIP_TEST_TIMEOUT_SCALE 1 CACHE STRING "Whole factor for every test timeout (a slow host)")
if(NOT CAMCLIP_TEST_TIMEOUT_SCALE MATCHES "^[1-9][0-9]*$")
    message(FATAL_ERROR "CAMCLIP_TEST_TIMEOUT_SCALE must be a whole number >= 1, not '${CAMCLIP_TEST_TIMEOUT_SCALE}'")
endif()
math(EXPR CAMCLIP_TEST_TIMEOUT "${CAMCLIP_TEST_TIMEOUT} * ${CAMCLIP_TEST_TIMEOUT_SCALE}")
foreach(seconds 900 7200 14400 172800)
    math(EXPR camclip_timeout_${seconds} "${seconds} * ${CAMCLIP_TEST_TIMEOUT_SCALE}")
endforeach()
# Gate G4 of the noding method. The default suite runs the
# regressions and the catalogue without its large cases and its pencils of 100 lines, with the
# comparisons of G4.11 in orientation 0 (those pencils, the named F8 cases and the random cases
# run in t_noding_long_catalogue); the long part (label long, configuration Long:
# `ctest -C Long` runs the whole gate of a stage, `ctest -C Long -L long` the long part alone)
# runs the 1,000-line pencils, the regressions and the catalogue with every comparison in every
# orientation, the other large cases, and 40,000 F8 cases of each of the five seeds, as separate
# tests that ctest -j runs side by side.
set(CAMCLIP_TEST_ARGS_t_noding 5 1 short)
# Gate G1 of the noding kernel: the count is per family; the
# default suite runs 18,182 random predicates of each family (about 2 minutes); the count of the
# gate, 1,000,000 random and 100,000 degenerate of each family, runs as t_exact_kernel_long_X1
# to _X11 (one family each, so that ctest -j runs them side by side), label long, in the
# configuration Long, like t_noding_long.
set(CAMCLIP_TEST_ARGS_t_exact_kernel 20261130 18182)
# Gate G2 of the noding method: the default suite runs the catalogue in
# every orientation and 200 random cases of each seed, without the large catalogue cases; the
# gate, t_construct_long (label long, configuration Long), runs the large cases too and 10,000
# random cases of each seed.
set(CAMCLIP_TEST_ARGS_t_construct 5 200 short)
# Gates G3 and G4w of the noding method: the forced ties of G4w, and the
# corpus of t_construct. The default suite runs 10 random cases of each seed, the catalogue
# without its large cases in orientations 0 and 1 (the oracle on orientation 0, not on the
# pencils of 100 lines), and the named F8 cases in orientation 0;
# the gate, t_cells_long (label long, configuration Long), runs every
# orientation with the oracle, the large cases, and 2,000 random cases of each seed.
set(CAMCLIP_TEST_ARGS_t_cells 5 10 short)
# Gate G6 of the noding method: the default suite runs each copy
# of the corpus once (one orientation, scale 1) and the offsets in every orientation; the gate,
# t_moves_long and t_moves_long_1 to _3 (label long, configuration Long), runs every copy
# reversed and with a rotated start in all eight orientations, each at every scale (compared
# with scale 1 bit for bit) and moved to 2^249 and 2^(k + 40), and reports the faces on more cases.
set(CAMCLIP_TEST_ARGS_t_moves 5 1 short)
# Gates G5 and G7 of the noding method (labels and extraction): the default suite runs the
# catalogue without its pencils of 100 lines in orientations 0 and 1 and 20 random cases of each
# family F0 to F9, 64 sample points a case; the gate, t_label_long and t_label_long_1 to _3 (label
# long, configuration Long; four parts), runs every orientation, the large cases and the
# pencils, and 200 random cases of each family with 768 sample points a case (10^5 points used
# per family).
set(CAMCLIP_TEST_ARGS_t_label 6 20 short)
# Booleans: p_boolean in the default suite runs 600 random cases (about 4 minutes on
# one core); the gate, p_boolean_long and p_boolean_long_1 to _7 (label long, configuration
# Long; eight parts), runs 100,000 under the policy.
set(CAMCLIP_TEST_ARGS_p_boolean 7 600)
# Offsets: p_offset in the default suite runs 400 random cases (about 2 minutes on one
# core); the gate, p_offset_long and p_offset_long_1 to _3 (label long, configuration Long; four
# parts), runs 10,000 under the policy.
set(CAMCLIP_TEST_ARGS_p_offset 8 400)
# Open offsets: p_openoffset in the default suite runs 60 random cases and d_open 24
# per family (each under a minute on one core); the gate, p_openoffset_long and
# p_openoffset_long_1 to _3 (label long, configuration Long; four parts of 2,500, each under an
# hour), runs 10,000 under the policy, and d_open_long 1,000 per family.
set(CAMCLIP_TEST_ARGS_p_openoffset 9 60)
set(CAMCLIP_TEST_ARGS_d_open 9 24)
# p_openoffset_h4 (default suite): case 864 of seed 91, an open path with an arc above the radius
# cap, whose offset has flat corners (no join) at the chords' vertices; the line tags of
# offsetOpen measured against the chorded arc. Under a second.
# The fuzz driver: d_fuzz in the default suite runs 3,300
# cases (150 of each of the 22 operations, under a minute on one core); the fuzz block below
# adds the million cases as long tests.
set(CAMCLIP_TEST_ARGS_d_fuzz 12 3300)
# Booleans: t_boolean runs in the default suite as four parts,
# t_boolean (part 1) and t_boolean_2 to _4, so that each stays well under the timeout; together
# they run every section of t_boolean 7 200 once. The whole run on one generator is
# `t_boolean 7 200` by hand, and with every scale t_boolean_long.
set(CAMCLIP_TEST_ARGS_t_boolean 7 200 part 1/4)
# Offsets: t_offset runs in the default suite as four parts, like
# t_boolean: t_offset (part 1) and t_offset_2 to _4, each well under the timeout on a loaded host;
# together they run every section of t_offset 8 6 once. The whole run on one generator is
# `t_offset 8 6` by hand; t_offset_long and t_offset_long_2 to _4 run the long form in the same parts.
set(CAMCLIP_TEST_ARGS_t_offset 8 6 part 1/4)
# Clearing: t_clearing (the fixed shapes), t_clearing_2 (outcomes, scale, proof, random), t_clearing_3 (rest machining) and
# t_clearing_4 (links of a smaller radius, notches), t_clearing_5 (leads) and t_clearing_6 (steps).
set(CAMCLIP_TEST_ARGS_t_clearing 20261220 40 part 1/6)
# The shared-end shortcuts: t_shared_end compares the shared-end shortcuts of two arc pieces, and
# of a line and an arc, with the exact kernel and the whole-part cover query of the run reduction with the
# halving, on 60,000 pairs of each family and the offsets of 30 chains (about 20 s on one core);
# t_shared_end_long and t_shared_end_long_1 to _4 (label long, configuration Long) run 2,000,000
# pairs of each family and 1,000 larger chains between them.
set(CAMCLIP_TEST_ARGS_t_shared_end 5 60000)
# The decisions of the kernel taken from distances and intervals before its stages:
# t_clear_decisions compares them with the exact stage alone on 1,500 scenes of nearly coincident
# arcs, lines and vertices (about 25 s on one core); t_clear_decisions_long and _1, _2 (label
# long, configuration Long) run 8,000 scenes each with their own seeds.
set(CAMCLIP_TEST_ARGS_t_clear_decisions 7 1500)

camclip_add_tests(unit)
if(TARGET t_boolean)
    foreach(part 2 3 4)
        add_test(NAME t_boolean_${part} COMMAND t_boolean 7 200 part ${part}/4)
        set_tests_properties(t_boolean_${part} PROPERTIES LABELS unit TIMEOUT ${CAMCLIP_TEST_TIMEOUT})
    endforeach()
endif()
if(TARGET t_offset)
    foreach(part 2 3 4)
        add_test(NAME t_offset_${part} COMMAND t_offset 8 6 part ${part}/4)
        set_tests_properties(t_offset_${part} PROPERTIES LABELS unit TIMEOUT ${CAMCLIP_TEST_TIMEOUT})
    endforeach()
endif()
if(TARGET t_clearing)
    add_test(NAME t_clearing_2 COMMAND t_clearing 20261220 40 part 2/6)
    set_tests_properties(t_clearing_2 PROPERTIES LABELS unit TIMEOUT ${CAMCLIP_TEST_TIMEOUT})
    add_test(NAME t_clearing_3 COMMAND t_clearing 20261220 40 part 3/6)
    set_tests_properties(t_clearing_3 PROPERTIES LABELS unit TIMEOUT ${CAMCLIP_TEST_TIMEOUT})
    add_test(NAME t_clearing_4 COMMAND t_clearing 20261220 40 part 4/6)
    set_tests_properties(t_clearing_4 PROPERTIES LABELS unit TIMEOUT ${CAMCLIP_TEST_TIMEOUT})
    add_test(NAME t_clearing_5 COMMAND t_clearing 20261220 40 part 5/6)
    set_tests_properties(t_clearing_5 PROPERTIES LABELS unit TIMEOUT ${CAMCLIP_TEST_TIMEOUT})
    add_test(NAME t_clearing_6 COMMAND t_clearing 20261220 40 part 6/6)
    set_tests_properties(t_clearing_6 PROPERTIES LABELS unit TIMEOUT ${CAMCLIP_TEST_TIMEOUT})
endif()
camclip_add_tests(property)
if(TARGET p_openoffset)
    add_test(NAME p_openoffset_h4 COMMAND p_openoffset 91 2000 long 864/2000)
    set_tests_properties(p_openoffset_h4 PROPERTIES LABELS property TIMEOUT ${CAMCLIP_TEST_TIMEOUT})
endif()
camclip_add_tests(replay)
if(CAMCLIP_HAVE_CLIPPER2)
    camclip_add_tests(diff camclip_clipper_oracle)
endif()

# The long tests are declared in files that ctest reads (TEST_INCLUDE_FILES), written at generate
# time because they name the test executables ($<TARGET_FILE>). A multi-config generator writes one
# file per configuration, and a small file chosen by ctest includes the one of the configuration
# that ctest -C names; for Long and Replay, which are not build configurations, that of Release (or
# of the first configuration).
get_property(camclip_multi_config GLOBAL PROPERTY GENERATOR_IS_MULTI_CONFIG)
function(camclip_test_include name content)
    set(file "${CMAKE_BINARY_DIR}/${name}.cmake")
    if(camclip_multi_config)
        file(GENERATE OUTPUT "${CMAKE_BINARY_DIR}/${name}-$<CONFIG>.cmake" CONTENT "${content}")
        set(configs ${CMAKE_CONFIGURATION_TYPES})
        if("Release" IN_LIST configs)
            list(REMOVE_ITEM configs Release)
            list(INSERT configs 0 Release)
        endif()
        set(base "${CMAKE_BINARY_DIR}/${name}")
        string(CONFIGURE [=[
set(camclip_include "")
if(CTEST_CONFIGURATION_TYPE AND EXISTS "@base@-${CTEST_CONFIGURATION_TYPE}.cmake")
    set(camclip_include "@base@-${CTEST_CONFIGURATION_TYPE}.cmake")
else()
    foreach(camclip_config @configs@)
        if(NOT camclip_include AND EXISTS "@base@-${camclip_config}.cmake")
            set(camclip_include "@base@-${camclip_config}.cmake")
        endif()
    endforeach()
endif()
if(camclip_include)
    include("${camclip_include}")
endif()
]=] chooser @ONLY)
        file(WRITE "${file}" "${chooser}")
    else()
        file(GENERATE OUTPUT "${file}" CONTENT "${content}")
    endif()
    set_property(DIRECTORY APPEND PROPERTY TEST_INCLUDE_FILES "${file}")
endfunction()

if(TARGET t_noding)
    # Declared in a file ctest reads rather than with CONFIGURATIONS Long, which hid the test
    # from `ctest -L long` without -C: every selection lists it, and it is
    # DISABLED (shown as "Not Run (Disabled)") unless the configuration is Long.
    set(noding_long "")
    # The three 1,000-line pencils of G4 run one orientation per test (orientation 1, at every
    # scale, takes about half of a pencil's time); the first keeps the name t_noding_long, which
    # config_long_label looks for. The large cases run one per test, the closed pencil of 1,000
    # lines one orientation per test. Run whole, the pencils took 12 hours and the large cases 5
    # on one processor; in parts the longest takes about 1 hour. The 40,000 F8 cases of each seed
    # run in 80 chunks of 500 (about 1 to 3 hours each), so that ctest -j keeps every processor
    # busy to the end of the gate. COST (about the seconds of each part)
    # makes ctest -j start the longest parts first when it has no times of its own.
    set(noding_parts "t_noding_long 5 0 pencils 1 1 4000" "t_noding_long_catalogue 5 0 catalogue 0 3000")
    foreach(pencil 1 2 3)
        foreach(r 0 1 2 3 4 5 6 7)
            if(NOT (pencil EQUAL 1 AND r EQUAL 1))
                if(r EQUAL 1)
                    set(cost 4000)
                else()
                    set(cost 1500)
                endif()
                list(APPEND noding_parts "t_noding_long_pencil_${pencil}_${r} 5 0 pencils ${pencil} ${r} ${cost}")
            endif()
        endforeach()
    endforeach()
    list(APPEND noding_parts "t_noding_long_large 5 0 large 1 300")
    foreach(r 0 1 2 3 4 5 6 7)
        list(APPEND noding_parts "t_noding_long_large_2_${r} 5 0 large 2 ${r} 2400")
    endforeach()
    foreach(part 3 4 5 6 7 8)
        list(APPEND noding_parts "t_noding_long_large_${part} 5 0 large ${part} 300")
    endforeach()
    foreach(seed 5 2027 31337 77 123)
        foreach(chunk RANGE 0 79)
            math(EXPR first "${chunk} * 500")
            list(APPEND noding_parts "t_noding_long_f8_${seed}_${chunk} ${seed} 500 f8 ${first} 3600")
        endforeach()
    endforeach()
    foreach(part IN LISTS noding_parts)
        separate_arguments(part)
        # the name, the arguments of t_noding, the cost last
        list(GET part 0 name)
        list(GET part -1 cost)
        list(LENGTH part n)
        math(EXPR nargs "${n} - 2")
        list(SUBLIST part 1 ${nargs} partArgs)
        list(JOIN partArgs " " partArgs)
        string(APPEND noding_long
"add_test(${name} \"$<TARGET_FILE:t_noding>\" ${partArgs})
set_tests_properties(${name} PROPERTIES LABELS long TIMEOUT ${camclip_timeout_172800} COST ${cost})
if(NOT CTEST_CONFIGURATION_TYPE MATCHES \"^[Ll][Oo][Nn][Gg]$\")
    set_tests_properties(${name} PROPERTIES DISABLED TRUE)
endif()
")
    endforeach()
    camclip_test_include(t_noding_long "${noding_long}")
    if(TARGET t_exact_kernel)
        set(kernel_long "")
        foreach(family RANGE 1 11)
            string(APPEND kernel_long
"add_test(t_exact_kernel_long_X${family} \"$<TARGET_FILE:t_exact_kernel>\" 20261130 1000000 X${family})
set_tests_properties(t_exact_kernel_long_X${family} PROPERTIES LABELS long TIMEOUT ${camclip_timeout_7200})
if(NOT CTEST_CONFIGURATION_TYPE MATCHES \"^[Ll][Oo][Nn][Gg]$\")
    set_tests_properties(t_exact_kernel_long_X${family} PROPERTIES DISABLED TRUE)
endif()
")
        endforeach()
        camclip_test_include(t_exact_kernel_long "${kernel_long}")
    endif()
    if(TARGET t_construct)
        # Gate G2 in eight parts (the whole run timed out at 7,200 s on loaded
        # hosts): t_construct_long is part 0 of 8, the others t_construct_long_1 to _7; together
        # they run every case of "all" once.
        set(construct_long "")
        foreach(part RANGE 0 7)
            if(part EQUAL 0)
                set(name t_construct_long)
            else()
                set(name t_construct_long_${part})
            endif()
            string(APPEND construct_long
"add_test(${name} \"$<TARGET_FILE:t_construct>\" 5 10000 all ${part}/8)
set_tests_properties(${name} PROPERTIES LABELS long TIMEOUT ${camclip_timeout_7200})
if(NOT CTEST_CONFIGURATION_TYPE MATCHES \"^[Ll][Oo][Nn][Gg]$\")
    set_tests_properties(${name} PROPERTIES DISABLED TRUE)
endif()
")
        endforeach()
        camclip_test_include(t_construct_long "${construct_long}")
    endif()
    if(TARGET t_clear_decisions)
        set(clear_long "")
        foreach(part RANGE 0 2)
            if(part EQUAL 0)
                set(name t_clear_decisions_long)
            else()
                set(name t_clear_decisions_long_${part})
            endif()
            math(EXPR seed "41 + ${part}")
            string(APPEND clear_long
"add_test(${name} \"$<TARGET_FILE:t_clear_decisions>\" ${seed} 8000)
set_tests_properties(${name} PROPERTIES LABELS long TIMEOUT 7200 COST 200)
if(NOT CTEST_CONFIGURATION_TYPE MATCHES \"^[Ll][Oo][Nn][Gg]$\")
    set_tests_properties(${name} PROPERTIES DISABLED TRUE)
endif()
")
        endforeach()
        camclip_test_include(t_clear_decisions_long "${clear_long}")
    endif()
    if(TARGET t_shared_end)
        # The shared-end shortcuts at 33 times the pairs of the default suite, with larger chains, in
        # five parts with their own seeds.
        set(shared_end_long "")
        foreach(part RANGE 0 4)
            if(part EQUAL 0)
                set(name t_shared_end_long)
            else()
                set(name t_shared_end_long_${part})
            endif()
            math(EXPR seed "17 + ${part}")
            string(APPEND shared_end_long
"add_test(${name} \"$<TARGET_FILE:t_shared_end>\" ${seed} 400000 long)
set_tests_properties(${name} PROPERTIES LABELS long TIMEOUT 7200 COST 200)
if(NOT CTEST_CONFIGURATION_TYPE MATCHES \"^[Ll][Oo][Nn][Gg]$\")
    set_tests_properties(${name} PROPERTIES DISABLED TRUE)
endif()
")
        endforeach()
        camclip_test_include(t_shared_end_long "${shared_end_long}")
    endif()
    if(TARGET t_geometry3)
        # The frames and primitives (V1 to V5 of docs/geometry3d.md) on 1,000,000 random cases
        # of each section, in eight parts with their own seeds (about 4 minutes each on one core).
        set(geometry3_long "")
        foreach(part RANGE 0 7)
            if(part EQUAL 0)
                set(name t_geometry3_long)
            else()
                set(name t_geometry3_long_${part})
            endif()
            math(EXPR seed "20261217 + ${part}")
            string(APPEND geometry3_long
"add_test(${name} \"$<TARGET_FILE:t_geometry3>\" ${seed} 1000000)
set_tests_properties(${name} PROPERTIES LABELS long TIMEOUT ${camclip_timeout_7200} COST 300)
if(NOT CTEST_CONFIGURATION_TYPE MATCHES \"^[Ll][Oo][Nn][Gg]$\")
    set_tests_properties(${name} PROPERTIES DISABLED TRUE)
endif()
")
        endforeach()
        camclip_test_include(t_geometry3_long "${geometry3_long}")
    endif()
    if(TARGET t_path3)
        # The 3D paths (V6 to V14 of docs/geometry3d.md) at 50 times the cases of the default
        # suite, in eight parts with their own seeds (about 25 minutes each on one core).
        set(path3_long "")
        foreach(part RANGE 0 7)
            if(part EQUAL 0)
                set(name t_path3_long)
            else()
                set(name t_path3_long_${part})
            endif()
            math(EXPR seed "20261317 + 100 * ${part}")
            string(APPEND path3_long
"add_test(${name} \"$<TARGET_FILE:t_path3>\" ${seed} 100000)
set_tests_properties(${name} PROPERTIES LABELS long TIMEOUT ${camclip_timeout_7200} COST 300)
if(NOT CTEST_CONFIGURATION_TYPE MATCHES \"^[Ll][Oo][Nn][Gg]$\")
    set_tests_properties(${name} PROPERTIES DISABLED TRUE)
endif()
")
        endforeach()
        camclip_test_include(t_path3_long "${path3_long}")
    endif()
    if(TARGET t_layered)
        # The layered solids (V15 to V19, V26, V27 of docs/geometry3d.md) at 25 times the random
        # cases of the default suite, in four parts with their own seeds (a few minutes each).
        set(layered_long "")
        foreach(part RANGE 0 3)
            if(part EQUAL 0)
                set(name t_layered_long)
            else()
                set(name t_layered_long_${part})
            endif()
            math(EXPR seed "20261417 + 100 * ${part}")
            string(APPEND layered_long
"add_test(${name} \"$<TARGET_FILE:t_layered>\" ${seed} 10000)
set_tests_properties(${name} PROPERTIES LABELS long TIMEOUT ${camclip_timeout_7200} COST 300)
if(NOT CTEST_CONFIGURATION_TYPE MATCHES \"^[Ll][Oo][Nn][Gg]$\")
    set_tests_properties(${name} PROPERTIES DISABLED TRUE)
endif()
")
        endforeach()
        camclip_test_include(t_layered_long "${layered_long}")
    endif()
    if(TARGET t_sweep3)
        # The cutter sweeps (V20 to V23 of docs/geometry3d.md) at about 33 times the random cases
        # of the default suite, in four parts with their own seeds.
        set(sweep3_long "")
        foreach(part RANGE 0 3)
            if(part EQUAL 0)
                set(name t_sweep3_long)
            else()
                set(name t_sweep3_long_${part})
            endif()
            math(EXPR seed "20261517 + 100 * ${part}")
            string(APPEND sweep3_long
"add_test(${name} \"$<TARGET_FILE:t_sweep3>\" ${seed} 10000)
set_tests_properties(${name} PROPERTIES LABELS long TIMEOUT ${camclip_timeout_7200} COST 300)
if(NOT CTEST_CONFIGURATION_TYPE MATCHES \"^[Ll][Oo][Nn][Gg]$\")
    set_tests_properties(${name} PROPERTIES DISABLED TRUE)
endif()
")
        endforeach()
        camclip_test_include(t_sweep3_long "${sweep3_long}")
    endif()
    if(TARGET t_localcut)
        # The local difference at six times the random cases of the default suite a part.
        set(localcut_long "")
        foreach(part RANGE 1 8)
            math(EXPR seed "20261219 + 100 * ${part}")
            string(APPEND localcut_long
"add_test(t_localcut_long_${part} \"$<TARGET_FILE:t_localcut>\" ${seed} 80)
set_tests_properties(t_localcut_long_${part} PROPERTIES LABELS long TIMEOUT ${camclip_timeout_7200} COST 100)
if(NOT CTEST_CONFIGURATION_TYPE MATCHES \"^[Ll][Oo][Nn][Gg]$\")
    set_tests_properties(t_localcut_long_${part} PROPERTIES DISABLED TRUE)
endif()
")
        endforeach()
        camclip_test_include(t_localcut_long "${localcut_long}")
    endif()
    if(TARGET t_ramp3)
        # The experimental ramps, helices and curved cutters at 20 times the random cases of the
        # default suite, in six parts with their own seeds. Time budget: 5 minutes per part on
        # the slowest host.
        set(ramp3_long "")
        foreach(part RANGE 0 5)
            if(part EQUAL 0)
                set(name t_ramp3_long)
            else()
                set(name t_ramp3_long_${part})
            endif()
            math(EXPR seed "20261818 + 100 * ${part}")
            string(APPEND ramp3_long
"add_test(${name} \"$<TARGET_FILE:t_ramp3>\" ${seed} 40)
set_tests_properties(${name} PROPERTIES LABELS long TIMEOUT ${camclip_timeout_7200} COST 100)
if(NOT CTEST_CONFIGURATION_TYPE MATCHES \"^[Ll][Oo][Nn][Gg]$\")
    set_tests_properties(${name} PROPERTIES DISABLED TRUE)
endif()
")
        endforeach()
        camclip_test_include(t_ramp3_long "${ramp3_long}")
    endif()
    if(TARGET r_release3)
        # The release fixtures and the seeded random invariants (V24, V25 and V28 of
        # docs/geometry3d.md) at 50 times the random cases of the default suite, in four parts
        # with their own seeds.
        set(release3_long "")
        foreach(part RANGE 0 3)
            if(part EQUAL 0)
                set(name r_release3_long)
            else()
                set(name r_release3_long_${part})
            endif()
            math(EXPR seed "20261817 + 100 * ${part}")
            string(APPEND release3_long
"add_test(${name} \"$<TARGET_FILE:r_release3>\" ${seed} 2000)
set_tests_properties(${name} PROPERTIES LABELS long TIMEOUT ${camclip_timeout_7200} COST 100)
if(NOT CTEST_CONFIGURATION_TYPE MATCHES \"^[Ll][Oo][Nn][Gg]$\")
    set_tests_properties(${name} PROPERTIES DISABLED TRUE)
endif()
")
        endforeach()
        camclip_test_include(r_release3_long "${release3_long}")
    endif()
    if(TARGET t_label)
        # Gates G5 and G7 in four parts, like t_moves_long: t_label_long is
        # part 0 of 4, the others t_label_long_1 to _3; together they run the whole gate.
        set(label_long "")
        foreach(part RANGE 0 3)
            if(part EQUAL 0)
                set(name t_label_long)
            else()
                set(name t_label_long_${part})
            endif()
            string(APPEND label_long
"add_test(${name} \"$<TARGET_FILE:t_label>\" 6 200 long ${part}/4)
set_tests_properties(${name} PROPERTIES LABELS long TIMEOUT ${camclip_timeout_172800})
if(NOT CTEST_CONFIGURATION_TYPE MATCHES \"^[Ll][Oo][Nn][Gg]$\")
    set_tests_properties(${name} PROPERTIES DISABLED TRUE)
endif()
")
        endforeach()
        camclip_test_include(t_label_long "${label_long}")
    endif()
    if(TARGET t_cells)
        # Gate G3 in eight parts (one run of the whole takes about 14,300 s on a
        # slower x86 workstation and can time out at 14,400 s under load): t_cells_long is part 0 of 8, the others
        # t_cells_long_1 to _7; together they run every case of "all" once.
        set(cells_long "")
        foreach(part RANGE 0 7)
            if(part EQUAL 0)
                set(name t_cells_long)
            else()
                set(name t_cells_long_${part})
            endif()
            string(APPEND cells_long
"add_test(${name} \"$<TARGET_FILE:t_cells>\" 5 2000 all ${part}/8)
set_tests_properties(${name} PROPERTIES LABELS long TIMEOUT ${camclip_timeout_14400} COST 20000)
if(NOT CTEST_CONFIGURATION_TYPE MATCHES \"^[Ll][Oo][Nn][Gg]$\")
    set_tests_properties(${name} PROPERTIES DISABLED TRUE)
endif()
")
        endforeach()
        camclip_test_include(t_cells_long "${cells_long}")
    endif()
    if(TARGET t_cell_shortcuts)
        # The shortcuts of the cell walks against the walks without them, bit for bit: 1,500 cases
        # of each family and seed, every orientation of the catalogue, in ten parts.
        set(cell_shortcuts_long "")
        foreach(part RANGE 0 9)
            if(part EQUAL 0)
                set(name t_cell_shortcuts_long)
            else()
                set(name t_cell_shortcuts_long_${part})
            endif()
            string(APPEND cell_shortcuts_long
"add_test(${name} \"$<TARGET_FILE:t_cell_shortcuts>\" 5 1500 ${part}/10)
set_tests_properties(${name} PROPERTIES LABELS long TIMEOUT ${camclip_timeout_14400} COST 250)
if(NOT CTEST_CONFIGURATION_TYPE MATCHES \"^[Ll][Oo][Nn][Gg]$\")
    set_tests_properties(${name} PROPERTIES DISABLED TRUE)
endif()
")
        endforeach()
        camclip_test_include(t_cell_shortcuts_long "${cell_shortcuts_long}")
    endif()
    if(TARGET t_moves)
        # Gate G6 in four parts: t_moves_long is part 0 of 4, the
        # others t_moves_long_1 to _3; together they run the whole gate.
        set(moves_long "")
        foreach(part RANGE 0 3)
            if(part EQUAL 0)
                set(name t_moves_long)
            else()
                set(name t_moves_long_${part})
            endif()
            string(APPEND moves_long
"add_test(${name} \"$<TARGET_FILE:t_moves>\" 5 20 long ${part}/4)
set_tests_properties(${name} PROPERTIES LABELS long TIMEOUT ${camclip_timeout_172800})
if(NOT CTEST_CONFIGURATION_TYPE MATCHES \"^[Ll][Oo][Nn][Gg]$\")
    set_tests_properties(${name} PROPERTIES DISABLED TRUE)
endif()
")
        endforeach()
        camclip_test_include(t_moves_long "${moves_long}")
    endif()
    if(TARGET t_boolean)
        # The catalogue as operands of the booleans at every scale 2^-10 to 2^10 (B1, B2,
        # B9, B12, B14, B15); the default suite runs 2^-10, 1 and 2^10.
        camclip_test_include(t_boolean_long
"add_test(t_boolean_long \"$<TARGET_FILE:t_boolean>\" 7 200 all)
set_tests_properties(t_boolean_long PROPERTIES LABELS long TIMEOUT ${camclip_timeout_172800} COST 50000)
if(NOT CTEST_CONFIGURATION_TYPE MATCHES \"^[Ll][Oo][Nn][Gg]$\")
    set_tests_properties(t_boolean_long PROPERTIES DISABLED TRUE)
endif()
")
        # The seed sweep of B16 (curves tangent at one point): four more
        # seeds, 600 random families each, so that the gate is not one seed's.
        set(boolean_b16 "")
        foreach(part 1 2 3 4)
            math(EXPR seed "1000 + 17 * ${part}")
            string(APPEND boolean_b16
"add_test(t_boolean_long_b16_${part} \"$<TARGET_FILE:t_boolean>\" ${seed} 600 b16)
set_tests_properties(t_boolean_long_b16_${part} PROPERTIES LABELS long TIMEOUT ${camclip_timeout_172800} COST 20000)
if(NOT CTEST_CONFIGURATION_TYPE MATCHES \"^[Ll][Oo][Nn][Gg]$\")
    set_tests_properties(t_boolean_long_b16_${part} PROPERTIES DISABLED TRUE)
endif()
")
        endforeach()
        # The seed sweep of B21 (tangent families outside the proved class):
        # two seeds, 200 random families each.
        foreach(part 1 2)
            math(EXPR seed "2000 + 31 * ${part}")
            string(APPEND boolean_b16
"add_test(t_boolean_long_b21_${part} \"$<TARGET_FILE:t_boolean>\" ${seed} 200 b21)
set_tests_properties(t_boolean_long_b21_${part} PROPERTIES LABELS long TIMEOUT ${camclip_timeout_172800} COST 20000)
if(NOT CTEST_CONFIGURATION_TYPE MATCHES \"^[Ll][Oo][Nn][Gg]$\")
    set_tests_properties(t_boolean_long_b21_${part} PROPERTIES DISABLED TRUE)
endif()
")
        endforeach()
        # The seed sweep of B22 (the sub-cases of tangent families built on purpose):
        # two seeds, 300 families each.
        foreach(part 1 2)
            math(EXPR seed "3000 + 37 * ${part}")
            string(APPEND boolean_b16
"add_test(t_boolean_long_b22_${part} \"$<TARGET_FILE:t_boolean>\" ${seed} 300 b22)
set_tests_properties(t_boolean_long_b22_${part} PROPERTIES LABELS long TIMEOUT ${camclip_timeout_172800} COST 20000)
if(NOT CTEST_CONFIGURATION_TYPE MATCHES \"^[Ll][Oo][Nn][Gg]$\")
    set_tests_properties(t_boolean_long_b22_${part} PROPERTIES DISABLED TRUE)
endif()
")
        endforeach()
        camclip_test_include(t_boolean_b16 "${boolean_b16}")
    endif()
    if(TARGET p_boolean)
        # The boolean gate (100,000 random cases under the policy) in eight parts: p_boolean_long is
        # part 0 of 8, the others p_boolean_long_1 to _7; together they run every case once.
        # COST makes ctest -j start these parts first: they are the longest tests of the suite.
        set(boolean_long "")
        foreach(part RANGE 0 7)
            if(part EQUAL 0)
                set(name p_boolean_long)
            else()
                set(name p_boolean_long_${part})
            endif()
            string(APPEND boolean_long
"add_test(${name} \"$<TARGET_FILE:p_boolean>\" 7 100000 long ${part}/8)
set_tests_properties(${name} PROPERTIES LABELS long TIMEOUT ${camclip_timeout_172800} COST 100000)
if(NOT CTEST_CONFIGURATION_TYPE MATCHES \"^[Ll][Oo][Nn][Gg]$\")
    set_tests_properties(${name} PROPERTIES DISABLED TRUE)
endif()
")
        endforeach()
        camclip_test_include(p_boolean_long "${boolean_long}")
    endif()
    if(TARGET p_offset)
        # The offset gate in four parts, like p_boolean_long.
        set(offset_long "")
        foreach(part RANGE 0 3)
            if(part EQUAL 0)
                set(name p_offset_long)
            else()
                set(name p_offset_long_${part})
            endif()
            string(APPEND offset_long
"add_test(${name} \"$<TARGET_FILE:p_offset>\" 8 10000 long ${part}/4)
set_tests_properties(${name} PROPERTIES LABELS long TIMEOUT ${camclip_timeout_172800})
if(NOT CTEST_CONFIGURATION_TYPE MATCHES \"^[Ll][Oo][Nn][Gg]$\")
    set_tests_properties(${name} PROPERTIES DISABLED TRUE)
endif()
")
        endforeach()
        # t_offset at 120 random loops in O9 and O10, and O13 on the full synthetic outline
        # at 0.5, 3, 25 and 76 mm; O2, O3, O4 and O10 at every scale
        # from 2^-10 to 2^10.
        # In four parts: t_offset_long (part 1) and t_offset_long_2 to _4.
        if(TARGET t_offset)
            foreach(part 1 2 3 4)
                if(part EQUAL 1)
                    set(name t_offset_long)
                else()
                    set(name t_offset_long_${part})
                endif()
                string(APPEND offset_long
"add_test(${name} \"$<TARGET_FILE:t_offset>\" 8 120 long part ${part}/4)
set_tests_properties(${name} PROPERTIES LABELS long TIMEOUT ${camclip_timeout_172800})
if(NOT CTEST_CONFIGURATION_TYPE MATCHES \"^[Ll][Oo][Nn][Gg]$\")
    set_tests_properties(${name} PROPERTIES DISABLED TRUE)
endif()
")
            endforeach()
        endif()
        # d_offset (C2 of row 8) at 2,000 cases per family.
        if(TARGET d_offset)
            string(APPEND offset_long
"add_test(d_offset_long \"$<TARGET_FILE:d_offset>\" 8 2000)
set_tests_properties(d_offset_long PROPERTIES LABELS long TIMEOUT ${camclip_timeout_172800})
if(NOT CTEST_CONFIGURATION_TYPE MATCHES \"^[Ll][Oo][Nn][Gg]$\")
    set_tests_properties(d_offset_long PROPERTIES DISABLED TRUE)
endif()
")
        endif()
        camclip_test_include(p_offset_long "${offset_long}")
    endif()
    if(TARGET p_openoffset)
        # The open offset gate in four parts, like p_offset_long.
        set(openoffset_long "")
        foreach(part RANGE 0 3)
            if(part EQUAL 0)
                set(name p_openoffset_long)
            else()
                set(name p_openoffset_long_${part})
            endif()
            string(APPEND openoffset_long
"add_test(${name} \"$<TARGET_FILE:p_openoffset>\" 9 10000 long ${part}/4)
set_tests_properties(${name} PROPERTIES LABELS long TIMEOUT ${camclip_timeout_172800})
if(NOT CTEST_CONFIGURATION_TYPE MATCHES \"^[Ll][Oo][Nn][Gg]$\")
    set_tests_properties(${name} PROPERTIES DISABLED TRUE)
endif()
")
        endforeach()
        if(TARGET d_open)
            string(APPEND openoffset_long
"add_test(d_open_long \"$<TARGET_FILE:d_open>\" 9 1000)
set_tests_properties(d_open_long PROPERTIES LABELS long TIMEOUT ${camclip_timeout_172800})
if(NOT CTEST_CONFIGURATION_TYPE MATCHES \"^[Ll][Oo][Nn][Gg]$\")
    set_tests_properties(d_open_long PROPERTIES DISABLED TRUE)
endif()
add_test(d_open_replay \"$<TARGET_FILE:d_open>\" replay \"${CMAKE_CURRENT_SOURCE_DIR}/tests/data/replay/d_open_f3_miter_219.txt\")
set_tests_properties(d_open_replay PROPERTIES LABELS replay TIMEOUT ${camclip_timeout_900})
if(NOT CTEST_CONFIGURATION_TYPE MATCHES \"^[Rr][Ee][Pp][Ll][Aa][Yy]$\")
    set_tests_properties(d_open_replay PROPERTIES DISABLED TRUE)
endif()
")
        endif()
        camclip_test_include(p_openoffset_long "${openoffset_long}")
    endif()
    add_test(NAME config_long_label
             COMMAND "${CMAKE_COMMAND}" "-DCTEST=${CMAKE_CTEST_COMMAND}" "-DDIR=${CMAKE_BINARY_DIR}"
                     "-DSUITE_TIMEOUT=${CAMCLIP_TEST_TIMEOUT}"
                     -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/LongLabelTest.cmake")
    set_tests_properties(config_long_label PROPERTIES LABELS config)
endif()
# Sweep: t_sweep, p_sweep (48 random cases) and d_sweep (16 per
# family) in the default suite, each under a minute on one core; the long part (label long,
# configuration Long) runs p_sweep_long and p_sweep_long_1 to _3 (4,000 random cases in four parts)
# and d_sweep_long (500 per family).
if(TARGET p_sweep OR TARGET d_sweep)
    set(sweep_long "")
    if(TARGET p_sweep)
        foreach(part RANGE 0 3)
            if(part EQUAL 0)
                set(name p_sweep_long)
            else()
                set(name p_sweep_long_${part})
            endif()
            string(APPEND sweep_long
"add_test(${name} \"$<TARGET_FILE:p_sweep>\" 10 4000 long ${part}/4)
set_tests_properties(${name} PROPERTIES LABELS long TIMEOUT ${camclip_timeout_172800})
if(NOT CTEST_CONFIGURATION_TYPE MATCHES \"^[Ll][Oo][Nn][Gg]$\")
    set_tests_properties(${name} PROPERTIES DISABLED TRUE)
endif()
")
        endforeach()
    endif()
    if(TARGET d_sweep)
        string(APPEND sweep_long
"add_test(d_sweep_long \"$<TARGET_FILE:d_sweep>\" 10 500)
set_tests_properties(d_sweep_long PROPERTIES LABELS long TIMEOUT ${camclip_timeout_172800})
if(NOT CTEST_CONFIGURATION_TYPE MATCHES \"^[Ll][Oo][Nn][Gg]$\")
    set_tests_properties(d_sweep_long PROPERTIES DISABLED TRUE)
endif()
")
    endif()
    # p_sweep_h4 (default suite): case 1803 of seed 10, a disc along an open path whose offset has
    # a round join written as a line; its tag must name the line (the circle shortcut
    # would name circle segment 0, T1 at 2.2e7 eps). Under a second.
    if(TARGET p_sweep)
        add_test(NAME p_sweep_h4 COMMAND p_sweep 10 1 case 1803)
        set_tests_properties(p_sweep_h4 PROPERTIES LABELS property TIMEOUT ${CAMCLIP_TEST_TIMEOUT})
    endif()
    camclip_test_include(sweep_long "${sweep_long}")
endif()

# Polyline (fitArcs, simplify, tidy). The default suite runs the
# fitArcs, simplify and tidy part of t_polyline at 300 cases a family and d_simplify at 200 (a few seconds each);
# the long tests (label long, configuration Long) run that part at 20,000 cases a
# family with the drawings at three tolerances and both offsets, and d_simplify at 10,000.
if(TARGET t_polyline)
    set(polyline_long
"add_test(t_polyline_long \"$<TARGET_FILE:t_polyline>\" 11 20000 long)
set_tests_properties(t_polyline_long PROPERTIES LABELS long TIMEOUT ${camclip_timeout_172800})
if(NOT CTEST_CONFIGURATION_TYPE MATCHES \"^[Ll][Oo][Nn][Gg]$\")
    set_tests_properties(t_polyline_long PROPERTIES DISABLED TRUE)
endif()
")
    if(TARGET d_simplify)
        string(APPEND polyline_long
"add_test(d_simplify_long \"$<TARGET_FILE:d_simplify>\" 11 10000)
set_tests_properties(d_simplify_long PROPERTIES LABELS long TIMEOUT ${camclip_timeout_172800})
if(NOT CTEST_CONFIGURATION_TYPE MATCHES \"^[Ll][Oo][Nn][Gg]$\")
    set_tests_properties(d_simplify_long PROPERTIES DISABLED TRUE)
endif()
")
    endif()
    camclip_test_include(t_polyline_long "${polyline_long}")
endif()
# Bench, fuzz and install.
#   d_fuzz_long, d_fuzz_long_1 to _7 (label long, configuration Long): the million random
#     differential cases under the policy, in eight parts of 125,000.
#   bench_targets (label bench, run alone): every timing target reported against
#     its target in a short run (the offset workloads at 3 mm, the CAM workloads); fails on a wrong result only.
#   config_install (label config): the library installed into the build tree and used by a
#     project of its own through find_package(CamClip); config_subdirectory (label long,
#     configuration Long) the same through add_subdirectory(), and config_subdirectory_config
#     (label config) that consumer configured only, its configuration checked.
if(TARGET d_fuzz)
    set(fuzz_long "")
    foreach(part RANGE 0 7)
        if(part EQUAL 0)
            set(name d_fuzz_long)
        else()
            set(name d_fuzz_long_${part})
        endif()
        string(APPEND fuzz_long
"add_test(${name} \"$<TARGET_FILE:d_fuzz>\" 12 1000000 long ${part}/8)
set_tests_properties(${name} PROPERTIES LABELS long TIMEOUT ${camclip_timeout_172800} COST 20000)
if(NOT CTEST_CONFIGURATION_TYPE MATCHES \"^[Ll][Oo][Nn][Gg]$\")
    set_tests_properties(${name} PROPERTIES DISABLED TRUE)
endif()
")
    endforeach()
    camclip_test_include(d_fuzz_long "${fuzz_long}")
    # d_fuzz_h2 (default suite): every case of seed 12 that failed in the first million-case run
    # on 1.0.0-rc1: 120 of Z22 (Z22.2, paths of one point), 14 of Z7
    # (Z7.3, corner booleans at their own eps), 2 of Z12 (Z12.5 and Z12.7: S3 below d, dropped of
    # chorded arcs). A few seconds.
    set(fuzz_h2_cases
        6049;9745;23847;26773;34649;40919;45297;48455;54141;68705;76757;77512;81157;102497;121593;
        128523;129491;130745;140975;142075;150237;151821;168981;169377;176615;195183;205501;209747;
        219471;222184;226511;238090;239212;243847;262173;266096;269895;304523;307038;311519;311915;
        334802;339173;351801;356883;381985;386561;392787;402357;403809;421145;427884;433201;438151;
        441891;456653;462681;464771;468665;474209;481315;499487;501995;502530;511961;520189;531475;
        538505;542035;550439;557831;574265;576113;583021;583813;595473;595957;603459;622687;638219;
        643697;647041;648522;651243;661077;671945;677929;688540;701982;702437;736163;736999;738297;
        744479;746393;746855;750155;751959;756161;756183;760891;760979;771165;773101;779437;780258;
        800205;820709;822425;842819;845393;849859;859539;862597;863741;869813;870891;886665;894783;
        921051;921909;924285;931237;942743;947583;951917;957989;961626;962499;962587;965315;978405;
        984873;988547;993189;994421)
    string(JOIN "," fuzz_h2_list ${fuzz_h2_cases})
    add_test(NAME d_fuzz_h2 COMMAND d_fuzz 12 0 cases ${fuzz_h2_list})
    set_tests_properties(d_fuzz_h2 PROPERTIES LABELS diff TIMEOUT ${CAMCLIP_TEST_TIMEOUT})
endif()
add_test(NAME config_install
         COMMAND "${CMAKE_COMMAND}" "-DSRC=${CMAKE_CURRENT_SOURCE_DIR}" "-DBUILD=${CMAKE_BINARY_DIR}"
                 "-DWORK=${CMAKE_BINARY_DIR}/install_test" "-DGEN=${CMAKE_GENERATOR}"
                 "-DCXX=${CMAKE_CXX_COMPILER}" "-DMAKE=${CMAKE_MAKE_PROGRAM}" -DMODE=install
                 -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/InstallTest.cmake")
set_tests_properties(config_install PROPERTIES LABELS config TIMEOUT ${camclip_timeout_900})
# The consumer of config_subdirectory configured only (no build of the library), with no build type
# of its own: CamClip must leave its configuration alone. A few seconds.
add_test(NAME config_subdirectory_config
         COMMAND "${CMAKE_COMMAND}" "-DSRC=${CMAKE_CURRENT_SOURCE_DIR}" "-DBUILD=${CMAKE_BINARY_DIR}"
                 "-DWORK=${CMAKE_BINARY_DIR}/subdirectory_config_test" "-DGEN=${CMAKE_GENERATOR}"
                 "-DCXX=${CMAKE_CXX_COMPILER}" "-DMAKE=${CMAKE_MAKE_PROGRAM}" -DMODE=subdirectory_config
                 -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/InstallTest.cmake")
set_tests_properties(config_subdirectory_config PROPERTIES LABELS config TIMEOUT ${camclip_timeout_900})
file(GENERATE OUTPUT "${CMAKE_BINARY_DIR}/config_subdirectory.cmake" CONTENT
"add_test(config_subdirectory \"${CMAKE_COMMAND}\" \"-DSRC=${CMAKE_CURRENT_SOURCE_DIR}\" \"-DBUILD=${CMAKE_BINARY_DIR}\" \"-DWORK=${CMAKE_BINARY_DIR}/subdirectory_test\" \"-DGEN=${CMAKE_GENERATOR}\" \"-DCXX=${CMAKE_CXX_COMPILER}\" \"-DMAKE=${CMAKE_MAKE_PROGRAM}\" -DMODE=subdirectory -P \"${CMAKE_CURRENT_SOURCE_DIR}/cmake/InstallTest.cmake\")
set_tests_properties(config_subdirectory PROPERTIES LABELS long TIMEOUT ${camclip_timeout_7200})
if(NOT CTEST_CONFIGURATION_TYPE MATCHES \"^[Ll][Oo][Nn][Gg]$\")
    set_tests_properties(config_subdirectory PROPERTIES DISABLED TRUE)
endif()
")
set_property(DIRECTORY APPEND PROPERTY TEST_INCLUDE_FILES "${CMAKE_BINARY_DIR}/config_subdirectory.cmake")

# Tests with timing budgets run alone, so that the other tests of the suite do not load the
# machine while they are timed. (Against the load of other users of the machine the budgets
# are measured as the sum over chunks of the work of the fastest run of each chunk, which no
# load can lower, and the code keeps a margin under them.)
foreach(timed t_boxtree t_clip t_query t_region_cost)
    if(TEST ${timed})
        set_tests_properties(${timed} PROPERTIES RUN_SERIAL TRUE)
    endif()
endforeach()

# ---- Tools --------------------------------------------------------------------------------

file(GLOB CAMCLIP_TOOL_SOURCES CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/tools/*.cpp")
foreach(source IN LISTS CAMCLIP_TOOL_SOURCES)
    get_filename_component(name "${source}" NAME_WE)
    add_executable(${name} "${source}")
    target_link_libraries(${name} PRIVATE camclip_testsupport camclip camclip_flags)
endforeach()

if(TARGET ccl_run)
    # The runners register themselves; they are compiled into the tool, not into a library,
    # so that the linker keeps them.
    file(GLOB CAMCLIP_CCL_RUNNERS CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/tests/ccl/*.cpp")
    target_sources(ccl_run PRIVATE ${CAMCLIP_CCL_RUNNERS})
    add_test(NAME ccl_cases
             COMMAND ccl_run "${CMAKE_CURRENT_SOURCE_DIR}/tests/data/cases")
    set_tests_properties(ccl_cases PROPERTIES LABELS cases)
endif()
# The offset workloads: tools/bench on bird1, bird2 and the synthetic
# outline at 0.5, 3, 25 and 76 mm; makeRegion and the outside and inside offsets, each the fastest
# of its runs (at least one round, more until 30 s have gone on the row: the method of the
# baseline). It fails on a wrong result only (status, attempt, doubtful faces, rejected edges,
# G14, P9, G6 as sets); the times are reported on every host, against the baseline where
# the timing gates are on. Run alone (label bench).
# A host without bird1.dxf and bird2.dxf in CAMCLIP_SAMPLE_DIR runs the generated stand-in outline
# only, and the tests are named for that (bench_offset_standin, bench_targets_standin), so that
# neither passes as the offset timing gate.
set(camclip_have_birds OFF)
if(CAMCLIP_SAMPLE_DIR AND EXISTS "${CAMCLIP_SAMPLE_DIR}/bird1.dxf" AND EXISTS "${CAMCLIP_SAMPLE_DIR}/bird2.dxf")
    set(camclip_have_birds ON)
endif()
if(TARGET bench AND camclip_have_birds)
    add_test(NAME bench_targets COMMAND bench 3 0 targets)
    set_tests_properties(bench_targets PROPERTIES LABELS bench RUN_SERIAL TRUE TIMEOUT ${CAMCLIP_TEST_TIMEOUT})
elseif(TARGET bench)
    add_test(NAME bench_targets_standin COMMAND bench 3 0 targets-standin)
    set_tests_properties(bench_targets_standin PROPERTIES LABELS bench RUN_SERIAL TRUE TIMEOUT ${CAMCLIP_TEST_TIMEOUT})
endif()
if(TARGET bench AND camclip_have_birds)
    add_test(NAME bench_offset COMMAND bench 1 30)
    set_tests_properties(bench_offset PROPERTIES LABELS bench RUN_SERIAL TRUE TIMEOUT ${camclip_timeout_7200})
elseif(TARGET bench)
    add_test(NAME bench_offset_standin COMMAND bench 1 30 standin)
    set_tests_properties(bench_offset_standin PROPERTIES LABELS bench RUN_SERIAL TRUE TIMEOUT ${camclip_timeout_7200})
endif()

# The public benchmark workload (tools/bench_workload.cpp on tests/support/workload.h): generated
# inputs only, so it runs the same on every host. It fails on a wrong result only, never on time.
#   t_workload (label unit, default suite): bench_workload --quick, a smoke run of a few seconds.
#   bench_workload (label bench, configuration Bench: ctest -C Bench -R bench_workload -V): the
#     table, k = 5; bench_workload_full the same with --full (the sweeps along 10,000 moves and
#     the closed pencil of 1,000 lines: many hours). Run alone.
# A/B: with a CamClip source tree in CAMCLIP_BENCH_REF_DIR (default abref/main of this tree when it
# holds src/ and include/; git archive main include src | tar -x -C abref/main), that tree is built
# as the library camclip_benchref and the same program, linked against it, as bench_workload_ref
# (its rows say build "ref", built only by the test bench_workload_ref_build, the fixture of the
# tests bench_workload_ref and bench_workload_ab that run it).
# bench_workload_ab (cmake/BenchAB.cmake) runs ref, current, ref, current with the arguments of
# CAMCLIP_BENCH_ARGS in the environment, else of the file abref/bench_args.txt, else --k 3, and
# prints the CSV lines of each run; tools/bench_compare.py compares the two builds from that log.
# The 3D benchmark (tools/bench3d.cpp): generated inputs with closed forms; it fails on a wrong
# result only. t_bench3d (label unit, default suite) runs bench3d --quick; bench3d (label bench,
# configuration Bench: ctest -C Bench -R "^bench3d$" -V) the whole table. Run alone.
if(TARGET bench3d)
    add_test(NAME t_bench3d COMMAND bench3d --quick)
    set_tests_properties(t_bench3d PROPERTIES LABELS unit TIMEOUT ${CAMCLIP_TEST_TIMEOUT})
    camclip_test_include(bench3d
"add_test(bench3d \"$<TARGET_FILE:bench3d>\")
set_tests_properties(bench3d PROPERTIES LABELS bench RUN_SERIAL TRUE TIMEOUT ${camclip_timeout_14400})
if(NOT CTEST_CONFIGURATION_TYPE MATCHES \"^[Bb][Ee][Nn][Cc][Hh]$\")
    set_tests_properties(bench3d PROPERTIES DISABLED TRUE)
endif()
")
endif()
# The experimental largest circle (tools/bench_medial.cpp): t_bench_medial (label unit, default suite)
# runs bench_medial --quick, medial_letters (label cases) replays tests/data/letters.
if(TARGET bench_medial)
    add_test(NAME t_bench_medial COMMAND bench_medial --quick)
    set_tests_properties(t_bench_medial PROPERTIES LABELS unit TIMEOUT ${CAMCLIP_TEST_TIMEOUT})
endif()
if(TARGET ccl_run)
    add_test(NAME medial_letters COMMAND ccl_run "${CMAKE_CURRENT_SOURCE_DIR}/tests/data/letters")
    set_tests_properties(medial_letters PROPERTIES LABELS cases TIMEOUT ${CAMCLIP_TEST_TIMEOUT})
endif()
# The experimental ramp benchmark (tools/bench_ramp3.cpp): t_bench_ramp3 (label unit, default
# suite) runs bench_ramp3 --quick; bench_ramp3 (label bench, configuration Bench) the table.
if(TARGET bench_ramp3)
    add_test(NAME t_bench_ramp3 COMMAND bench_ramp3 --quick)
    set_tests_properties(t_bench_ramp3 PROPERTIES LABELS unit TIMEOUT ${CAMCLIP_TEST_TIMEOUT})
    camclip_test_include(bench_ramp3
"add_test(bench_ramp3 \"$<TARGET_FILE:bench_ramp3>\")
set_tests_properties(bench_ramp3 PROPERTIES LABELS bench RUN_SERIAL TRUE TIMEOUT ${camclip_timeout_7200})
if(NOT CTEST_CONFIGURATION_TYPE MATCHES \"^[Bb][Ee][Nn][Cc][Hh]$\")
    set_tests_properties(bench_ramp3 PROPERTIES DISABLED TRUE)
endif()
")
endif()
if(TARGET bench_workload)
    add_test(NAME t_workload COMMAND bench_workload --quick)
    set_tests_properties(t_workload PROPERTIES LABELS unit TIMEOUT ${CAMCLIP_TEST_TIMEOUT})
    if(NOT DEFINED CAMCLIP_BENCH_REF_DIR AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/abref/main/src"
       AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/abref/main/include/camclip")
        set(CAMCLIP_BENCH_REF_DIR "${CMAKE_CURRENT_SOURCE_DIR}/abref/main")
    endif()
    set(bench_workload_tests
"add_test(bench_workload \"$<TARGET_FILE:bench_workload>\" --k 5)
set_tests_properties(bench_workload PROPERTIES LABELS bench RUN_SERIAL TRUE TIMEOUT ${camclip_timeout_7200})
add_test(bench_workload_full \"$<TARGET_FILE:bench_workload>\" --k 5 --full)
set_tests_properties(bench_workload_full PROPERTIES LABELS bench RUN_SERIAL TRUE TIMEOUT ${camclip_timeout_172800})
")
    if(CAMCLIP_BENCH_REF_DIR)
        message(STATUS "CamClip: bench_workload_ref is built from ${CAMCLIP_BENCH_REF_DIR}")
        set(ref_sources "")
        foreach(module IN LISTS CAMCLIP_MODULE_DIRS)
            file(GLOB_RECURSE module_sources CONFIGURE_DEPENDS "${CAMCLIP_BENCH_REF_DIR}/src/${module}/*.cpp")
            list(APPEND ref_sources ${module_sources})
        endforeach()
        add_library(camclip_benchref STATIC EXCLUDE_FROM_ALL ${ref_sources})
        target_include_directories(camclip_benchref PUBLIC "${CAMCLIP_BENCH_REF_DIR}/include"
                                   PRIVATE "${CAMCLIP_BENCH_REF_DIR}/src")
        target_compile_features(camclip_benchref PUBLIC cxx_std_17)
        target_link_libraries(camclip_benchref PUBLIC Threads::Threads)
        target_compile_options(camclip_benchref PRIVATE ${camclip_compile_options})
        # The options of the long double form and of the paranoid checks, as for camclip.
        foreach(opt CAMCLIP_LD_NATIVE CAMCLIP_LD_DOUBLE CAMCLIP_PARANOID)
            if(${opt})
                target_compile_definitions(camclip_benchref PUBLIC ${opt}=1)
            endif()
        endforeach()
        # The generator and the program of this tree, on the reference library. Not built by
        # default: the test bench_workload_ref_build builds it before the tests that run it.
        add_executable(bench_workload_ref EXCLUDE_FROM_ALL "${CMAKE_CURRENT_SOURCE_DIR}/tools/bench_workload.cpp"
                       "${CMAKE_CURRENT_SOURCE_DIR}/tests/support/workload.cpp"
                       "${CMAKE_CURRENT_SOURCE_DIR}/tests/support/gen.cpp")
        target_include_directories(bench_workload_ref PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/tests/support")
        target_compile_definitions(bench_workload_ref PRIVATE CAMCLIP_BENCH_BUILD="ref")
        target_link_libraries(bench_workload_ref PRIVATE camclip_benchref camclip_flags)
        string(APPEND bench_workload_tests
"add_test(bench_workload_ref_build \"${CMAKE_COMMAND}\" --build \"${CMAKE_BINARY_DIR}\" --target bench_workload_ref)
set_tests_properties(bench_workload_ref_build PROPERTIES LABELS bench RUN_SERIAL TRUE FIXTURES_SETUP benchref TIMEOUT ${camclip_timeout_7200})
add_test(bench_workload_ref \"$<TARGET_FILE:bench_workload_ref>\" --k 5)
set_tests_properties(bench_workload_ref PROPERTIES LABELS bench RUN_SERIAL TRUE FIXTURES_REQUIRED benchref TIMEOUT ${camclip_timeout_7200})
add_test(bench_workload_ab \"${CMAKE_COMMAND}\" \"-DA=$<TARGET_FILE:bench_workload_ref>\" \"-DB=$<TARGET_FILE:bench_workload>\" \"-DSRC=${CMAKE_CURRENT_SOURCE_DIR}\" -P \"${CMAKE_CURRENT_SOURCE_DIR}/cmake/BenchAB.cmake\")
set_tests_properties(bench_workload_ab PROPERTIES LABELS bench RUN_SERIAL TRUE FIXTURES_REQUIRED benchref TIMEOUT ${camclip_timeout_172800})
")
    endif()
    set(bench_workload_names bench_workload bench_workload_full)
    if(CAMCLIP_BENCH_REF_DIR)
        list(APPEND bench_workload_names bench_workload_ref_build bench_workload_ref bench_workload_ab)
    endif()
    string(REPLACE ";" " " bench_workload_names "${bench_workload_names}")
    string(APPEND bench_workload_tests
"if(NOT CTEST_CONFIGURATION_TYPE MATCHES \"^[Bb][Ee][Nn][Cc][Hh]$\")
    set_tests_properties(${bench_workload_names} PROPERTIES DISABLED TRUE)
endif()
")
    camclip_test_include(bench_workload "${bench_workload_tests}")
endif()

# ---- The configure check, checked ---------------------------------------------------------

add_test(NAME config_noclipper
         COMMAND "${CMAKE_COMMAND}"
                 "-DSRC=${CMAKE_CURRENT_SOURCE_DIR}"
                 "-DWORK=${CMAKE_BINARY_DIR}/noclipper_test"
                 "-DGEN=${CMAKE_GENERATOR}"
                 "-DCXX=${CMAKE_CXX_COMPILER}"
                 "-DMAKE=${CMAKE_MAKE_PROGRAM}"
                 -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/NoClipperTest.cmake")
set_tests_properties(config_noclipper PROPERTIES LABELS config)

# ---- Examples (clip_vs_clipper2 only when the Clipper2 oracle is available) ----------------

if(CAMCLIP_HAVE_CLIPPER2)
    add_subdirectory(examples/clip_vs_clipper2)
endif()
add_subdirectory(examples/fit_arcs)
add_subdirectory(examples/helix_split)
add_subdirectory(examples/medial_axis)
add_subdirectory(examples/profile_lines)
add_subdirectory(examples/stock3d)
