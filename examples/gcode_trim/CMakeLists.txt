# G-code Trim: trim a G-code toolpath to a closed boundary with CamClip. See README.md.
#
# A standalone project: it builds the CamClip library from this tree (without its tests) and
# compiles the minimal DXF reader of the test support directly into the tool. It needs CMake 3.20
# or later and a C++17 compiler; the window needs Qt 6 (Widgets) built for the same compiler, found
# through CMAKE_PREFIX_PATH. -DGCODE_TRIM_GUI=OFF builds the command line tool without Qt.
#
#   cmake -S examples/gcode_trim -B examples/gcode_trim/build -G Ninja \
#         -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH=<Qt 6 prefix, for example .../6.x/mingw_64>
#   cmake --build examples/gcode_trim/build -j4
#   ctest --test-dir examples/gcode_trim/build --output-on-failure
#   cmake --build examples/gcode_trim/build --target deploy    (windeployqt into build/deploy)

cmake_minimum_required(VERSION 3.20)
project(GcodeTrim VERSION 0.1 LANGUAGES CXX)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

set(CAMCLIP_ROOT "${CMAKE_CURRENT_SOURCE_DIR}/../.." CACHE PATH "The CamClip source tree")
set(CAMCLIP_BUILD_TESTS OFF CACHE BOOL "" FORCE)
add_subdirectory("${CAMCLIP_ROOT}" camclip)

# The warnings and floating-point flags of CamClip's own build, for the tool's sources: -O2, not
# -O3, and no fused multiply-add.
string(REPLACE "-O3" "-O2" CMAKE_CXX_FLAGS_RELEASE "${CMAKE_CXX_FLAGS_RELEASE}")
add_library(gcode_trim_flags INTERFACE)
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(gcode_trim_flags INTERFACE
        -Wall -Wextra -Wpedantic -Wconversion -ffp-contract=off)
elseif(MSVC)
    target_compile_options(gcode_trim_flags INTERFACE /W4 /fp:precise)
    target_compile_definitions(gcode_trim_flags INTERFACE _CRT_SECURE_NO_WARNINGS)
endif()

option(GCODE_TRIM_GUI "Build the Qt window (needs Qt 6 Widgets)" ON)

# ---- The core: parser, boundary, trim, verification, command line (no Qt) -----------------

add_library(gcode_trim_core STATIC
    src/gcode.cpp
    src/boundary.cpp
    src/trim.cpp
    src/verify.cpp
    src/session.cpp
    src/options.cpp
    src/cli.cpp
    "${CAMCLIP_ROOT}/tests/support/dxfmin.cpp"
    "${CAMCLIP_ROOT}/tests/support/gen.cpp")
target_include_directories(gcode_trim_core PUBLIC
    "${CMAKE_CURRENT_SOURCE_DIR}/src"
    "${CAMCLIP_ROOT}/tests/support")
target_link_libraries(gcode_trim_core PUBLIC camclip PRIVATE gcode_trim_flags)

add_executable(gcode_trim_cli src/cli_main.cpp)
target_link_libraries(gcode_trim_cli PRIVATE gcode_trim_core gcode_trim_flags)
if(MINGW)
    # Runs from any shell: without this it binds to whatever libstdc++-6.dll is first on the
    # path (Git for Windows ships one), and crashes.
    target_link_options(gcode_trim_cli PRIVATE -static)
endif()

# ---- The window ---------------------------------------------------------------------------

if(GCODE_TRIM_GUI)
    find_package(Qt6 REQUIRED COMPONENTS Widgets)
    set(CMAKE_AUTOMOC ON)
    add_executable(gcode_trim WIN32
        src/main.cpp
        src/mainwindow.cpp
        src/mainwindow.h
        src/previewview.cpp
        src/previewview.h)
    target_link_libraries(gcode_trim PRIVATE gcode_trim_core Qt6::Widgets gcode_trim_flags)

    if(WIN32)
        get_target_property(qmake_location Qt6::qmake IMPORTED_LOCATION)
        get_filename_component(qt_bin "${qmake_location}" DIRECTORY)
        add_custom_target(deploy
            COMMAND "${CMAKE_COMMAND}" -E make_directory "${CMAKE_BINARY_DIR}/deploy"
            COMMAND "${CMAKE_COMMAND}" -E copy "$<TARGET_FILE:gcode_trim>"
                    "$<TARGET_FILE:gcode_trim_cli>" "${CMAKE_BINARY_DIR}/deploy"
            COMMAND "${qt_bin}/windeployqt.exe" --release --no-translations
                    "${CMAKE_BINARY_DIR}/deploy/gcode_trim.exe"
            DEPENDS gcode_trim gcode_trim_cli
            COMMENT "windeployqt into ${CMAKE_BINARY_DIR}/deploy"
            VERBATIM)
    endif()
endif()

# ---- Checks: trim the samples with every boundary source and verify --------------------------

enable_testing()
set(S "${CMAKE_CURRENT_SOURCE_DIR}/samples")
set(T "${CMAKE_BINARY_DIR}/test_out")
file(MAKE_DIRECTORY "${T}")
add_test(NAME trim_dxf_inside COMMAND gcode_trim_cli --cli --verify --date 2026-01-01
         "${S}/facing.nc" "${S}/part.dxf" "${T}/dxf_inside.nc")
add_test(NAME trim_dxf_outside COMMAND gcode_trim_cli --cli --verify --outside --date 2026-01-01
         "${S}/facing.nc" "${S}/part.dxf" "${T}/dxf_outside.nc")
add_test(NAME trim_chain_inside COMMAND gcode_trim_cli --cli --verify --date 2026-01-01
         --boundary-from-gcode 13 "${S}/profile_and_face.nc" "${T}/chain_inside.nc")
add_test(NAME trim_shapes_outside COMMAND gcode_trim_cli --cli --verify --outside
         --date 2026-01-01 --rect 5,5,20,12 --rect 95,50,20,15 --circle 60,40,9
         "${S}/facing.nc" "${T}/shapes_outside.nc")
add_test(NAME trim_all_sources COMMAND gcode_trim_cli --cli --verify --date 2026-01-01
         --boundary-from-gcode 13 --circle 60,40,9
         "${S}/profile_and_face.nc" "${S}/part.dxf" "${T}/all_sources.nc")
add_test(NAME trim_inch_inside COMMAND gcode_trim_cli --cli --verify --date 2026-01-01
         "${S}/facing_inch.nc" "${S}/part.dxf" "${T}/inch_inside.nc")
