# CamClip v1. SPDX-License-Identifier: MIT
#
# config_install and config_subdirectory: the two ways the README
# gives to use CamClip from another CMake project, each tried on a project of its own.
#
#   MODE=install        cmake --install of the build into WORK/prefix, then a consumer that calls
#                       find_package(CamClip 1.0 REQUIRED) with CMAKE_PREFIX_PATH=WORK/prefix
#   MODE=subdirectory   a consumer that calls add_subdirectory() on the source tree (the library
#                       is built again inside it, without the tests)
#   MODE=subdirectory_config
#                       the same consumer, configured only, with no build type of its own
#
# The consumer builds a region, offsets it, prints the version and the area, and must run with
# status Ok and the area of the grown disc. Through add_subdirectory() CamClip must leave the
# consumer's configuration alone: the consumer's build type stays as the
# consumer gave it (empty in subdirectory_config), its cache gets no CAMCLIP_ entry, and its build
# has none of CamClip's developer targets (the oracle check, the header check, the tests); the
# library is CamClip's only target there, and a library of the consumer that links it can be
# installed and exported.
#
#   cmake -DSRC=<source tree> -DBUILD=<build tree> -DWORK=<scratch dir> -DGEN=<generator>
#         -DCXX=<compiler> [-DMAKE=<make program>] -DMODE=install|subdirectory -P cmake/InstallTest.cmake

foreach(v SRC BUILD WORK GEN CXX MODE)
    if(NOT ${v})
        message(FATAL_ERROR "InstallTest.cmake: -D${v}= is missing")
    endif()
endforeach()

file(REMOVE_RECURSE "${WORK}")
file(MAKE_DIRECTORY "${WORK}/consumer")

function(run what)
    execute_process(COMMAND ${ARGN} RESULT_VARIABLE rc OUTPUT_VARIABLE out ERROR_VARIABLE err)
    if(NOT rc EQUAL 0)
        message(FATAL_ERROR "${what} failed (${rc}):\n${out}\n${err}")
    endif()
    set(last_output "${out}" PARENT_SCOPE)
endfunction()

if(MODE STREQUAL "install")
    run("cmake --install" "${CMAKE_COMMAND}" --install "${BUILD}" --prefix "${WORK}/prefix")
    foreach(f include/camclip/camclip.h include/camclip/version.h include/camclip/camclip3d.h
              include/camclip/geometry3.h include/camclip/path3.h include/camclip/layered_solid.h include/camclip/sweep3.h
              lib/cmake/CamClip/CamClipConfig.cmake
              lib/cmake/CamClip/CamClipConfigVersion.cmake lib/cmake/CamClip/CamClipTargets.cmake)
        if(NOT EXISTS "${WORK}/prefix/${f}")
            message(FATAL_ERROR "the install has no ${f}")
        endif()
    endforeach()
    set(use [=[find_package(CamClip 1.0 REQUIRED)]=])
elseif(MODE STREQUAL "subdirectory" OR MODE STREQUAL "subdirectory_config")
    # The library is the only target CamClip makes in the consumer; a library of the
    # consumer that links camclip can be installed and exported with the consumer's own targets
    # (this needs camclip in an export set).
    set(use "add_subdirectory(\"${SRC}\" camclip)
get_property(camclip_targets DIRECTORY \"${SRC}\" PROPERTY BUILDSYSTEM_TARGETS)
if(NOT camclip_targets STREQUAL \"camclip\")
    message(FATAL_ERROR \"CamClip made the targets '\${camclip_targets}' in the consumer, not camclip only\")
endif()
add_library(consumer_lib STATIC lib.cpp)
target_link_libraries(consumer_lib PRIVATE camclip::camclip)
install(TARGETS consumer_lib EXPORT ConsumerTargets ARCHIVE DESTINATION lib)
install(EXPORT ConsumerTargets DESTINATION lib/cmake/Consumer)")
    file(WRITE "${WORK}/consumer/lib.cpp" [=[
#include <camclip/camclip.h>

double consumerArea() { return camclip::makeRegion(camclip::circle({0, 0}, 1)).area(); }
]=])
else()
    message(FATAL_ERROR "MODE must be install, subdirectory or subdirectory_config")
endif()

file(WRITE "${WORK}/consumer/CMakeLists.txt" "cmake_minimum_required(VERSION 3.20)
project(CamClipConsumer LANGUAGES CXX)
${use}
add_executable(consumer main.cpp)
target_link_libraries(consumer PRIVATE camclip::camclip)
add_executable(consumer3d main3d.cpp)
target_link_libraries(consumer3d PRIVATE camclip::camclip)
if(MINGW)
    target_link_options(consumer PRIVATE -static)
    target_link_options(consumer3d PRIVATE -static)
endif()
")
# The opt-in 3D headers, used by a consumer of their own: a frame, a projection and a lift back,
# a helix split at a level and joined back, a slab removed from a prism, and a cutter's slot.
file(WRITE "${WORK}/consumer/main3d.cpp" [=[
#include <camclip/camclip3d.h>
#include <cmath>
#include <cstdio>

int main()
{
    using namespace camclip;
    const Result3<Frame3> f = makeFrame(Point3{1, 2, 3}, Vector3{0, 0, 2}, Vector3{1, 1, 0});
    if (!f.hasValue())
        return 1;
    const Result3<Point3> local = project(*f.value, Point3{4, 5, 6});
    const Result3<Point3> back = local.hasValue() ? lift(*f.value, *local.value) : Result3<Point3>();
    const double err = back.hasValue() ? distance(*back.value, Point3{4, 5, 6}) : 1.0;
    const Result3<Segment3> h = arc3(Point3{10, 0, 0}, Point3{10, 0, -12}, Point3{0, 0, 0}, false, 3);
    const Result3<std::pair<Segment3, Segment3>> parts = h.hasValue() ? splitAtLevel(*h.value, -6.0)
                                                                      : Result3<std::pair<Segment3, Segment3>>();
    const Result3<Segment3> joined = parts.hasValue() ? join(parts.value->first, parts.value->second)
                                                      : Result3<Segment3>();
    const bool helixOk = joined.hasValue() && *joined.value == *h.value;
    const Result3<LayeredSolid> stock = extrude(makeRegion(rect(0, 0, 4, 4)), -2.0, 0.0);
    const Result3<LayeredSolid> pocket = extrude(makeRegion(rect(1, 1, 3, 3)), -1.0, 0.0);
    const Result3<LayeredSolid> left = stock.hasValue() && pocket.hasValue() ? subtract(*stock.value, *pocket.value)
                                                                             : Result3<LayeredSolid>();
    const Result3<double> v = left.hasValue() ? volume(*left.value) : Result3<double>();
    const bool solidOk = v.hasValue() && *v.value == 28.0;
    // A slot of a flat-ended cutter of radius 0.5 from (1, 2) to (3, 2) at tip level -1.
    LayeredSolid slotted = stock.hasValue() ? *stock.value : LayeredSolid();
    Cutter3 cutter;
    cutter.radius = 0.5;
    cutter.length = 3.0;
    const Result3<Segment3> mv = line3(Point3{1, 2, -1}, Point3{3, 2, -1});
    const Result3<Path3> path = mv.hasValue() ? makePath3(Frame3(), {*mv.value}) : Result3<Path3>();
    const Result3<std::size_t> cut = path.hasValue() ? cutStock(slotted, *path.value, {true}, cutter)
                                                     : Result3<std::size_t>();
    const Result3<double> vs = cut.hasValue() ? volume(slotted) : Result3<double>();
    const double slot = 3.14159265358979323846 * 0.25 + 2.0;   // pi r^2 + 2 r L, one unit deep
    const bool slotOk = vs.hasValue() && std::fabs(*vs.value - (32.0 - slot)) < 1e-9;
    std::printf("CamClip 3D: status %d, round trip %.3g, helix %s, solid %s, slot %s\n", static_cast<int>(back.status),
                err, helixOk ? "joined" : "failed", solidOk ? "cut" : "failed", slotOk ? "cut" : "failed");
    return back.status == Status3::Ok && err < 1e-12 && helixOk && solidOk && slotOk ? 0 : 1;
}
]=])
file(WRITE "${WORK}/consumer/main.cpp" [=[
#include <camclip/camclip.h>
#include <cmath>
#include <cstdio>

int main()
{
    using namespace camclip;
    const Region disc = makeRegion(circle({0, 0}, 10));
    Report report;
    const Region grown = offset(disc, 2.0, OffsetOptions(), &report);
    std::printf("CamClip %s: status %d, area %.6f\n", versionString(), static_cast<int>(report.status), grown.area());
    const double want = 3.14159265358979323846 * 144.0;
    return report.status == Status::Ok && std::fabs(grown.area() - want) < 1e-3 ? 0 : 1;
}
]=])

set(args -S "${WORK}/consumer" -B "${WORK}/build" -G "${GEN}" "-DCMAKE_CXX_COMPILER=${CXX}")
if(MODE STREQUAL "subdirectory_config")
    # The build type that CMake itself gives a project that sets none: empty, or Debug for the
    # compilers with the MSVC command line.
    get_filename_component(cxx_name "${CXX}" NAME_WE)
    string(TOLOWER "${cxx_name}" cxx_name)
    if(cxx_name STREQUAL "cl" OR cxx_name STREQUAL "clang-cl")
        set(want_build_type Debug)
    else()
        set(want_build_type "")
    endif()
else()
    set(want_build_type Release)
    list(APPEND args -DCMAKE_BUILD_TYPE=Release)
endif()
if(MAKE)
    list(APPEND args "-DCMAKE_MAKE_PROGRAM=${MAKE}")
endif()
if(MODE STREQUAL "install")
    list(APPEND args "-DCMAKE_PREFIX_PATH=${WORK}/prefix")
endif()
run("configuring the consumer" "${CMAKE_COMMAND}" ${args})
if(MODE MATCHES "^subdirectory")
    file(STRINGS "${WORK}/build/CMakeCache.txt" cache)
    foreach(line IN LISTS cache)
        if(line MATCHES "^CMAKE_BUILD_TYPE:[A-Z]+=(.*)$")
            if(NOT "${CMAKE_MATCH_1}" STREQUAL "${want_build_type}")
                message(FATAL_ERROR "add_subdirectory changed the consumer's CMAKE_BUILD_TYPE to '${CMAKE_MATCH_1}'")
            endif()
        elseif(line MATCHES "^(CAMCLIP_[A-Za-z0-9_]*):" OR line MATCHES "^(CMAKE_INSTALL_[A-Z]*DIR):")
            # The consumer does not include GNUInstallDirs: a CMAKE_INSTALL_..DIR entry is CamClip's.
            message(FATAL_ERROR "add_subdirectory put ${CMAKE_MATCH_1} into the consumer's cache")
        endif()
    endforeach()
    set(build_files "")
    foreach(f build.ninja Makefile camclip/Makefile)
        if(EXISTS "${WORK}/build/${f}")
            file(READ "${WORK}/build/${f}" text)
            string(APPEND build_files "${text}")
        endif()
    endforeach()
    if(build_files STREQUAL "")
        message(FATAL_ERROR "no build file of the consumer to read")
    endif()
    foreach(target camclip_noclipper camclip_header_check camclip_testsupport t_region t_offset bench)
        string(FIND "${build_files}" "${target}" at)
        if(NOT at EQUAL -1)
            message(FATAL_ERROR "add_subdirectory added the target ${target} to the consumer's build")
        endif()
    endforeach()
    string(FIND "${build_files}" "camclip" at)
    if(at EQUAL -1)
        message(FATAL_ERROR "the consumer's build does not build the library")
    endif()
    if(MODE STREQUAL "subdirectory_config")
        message(STATUS "subdirectory_config: build type, cache and targets of the consumer as they should be")
        return()
    endif()
endif()
run("building the consumer" "${CMAKE_COMMAND}" --build "${WORK}/build" -j 2)
find_program(consumer_exe consumer PATHS "${WORK}/build" NO_DEFAULT_PATH)
if(NOT consumer_exe)
    message(FATAL_ERROR "the consumer was not built")
endif()
run("running the consumer" "${consumer_exe}")
message(STATUS "${MODE}: ${last_output}")
file(STRINGS "${SRC}/CMakeLists.txt" project_line REGEX "^project\\(CamClip VERSION ")
string(REGEX MATCH "VERSION ([0-9]+\\.[0-9]+\\.[0-9]+)" project_line "${project_line}")
set(project_version "${CMAKE_MATCH_1}")
string(REPLACE "." "\\." version_regex "${project_version}")
if(project_version STREQUAL "" OR NOT last_output MATCHES "CamClip ${version_regex}: status 0")
    message(FATAL_ERROR "the consumer printed: ${last_output}")
endif()
find_program(consumer3d_exe consumer3d PATHS "${WORK}/build" NO_DEFAULT_PATH)
if(NOT consumer3d_exe)
    message(FATAL_ERROR "the 3D consumer was not built")
endif()
run("running the 3D consumer" "${consumer3d_exe}")
message(STATUS "${MODE}: ${last_output}")
if(NOT last_output MATCHES "CamClip 3D: status 0")
    message(FATAL_ERROR "the 3D consumer printed: ${last_output}")
endif()
