# Example: profile on the lines of a DXF and write G-code with G2/G3 arcs; see README.md.
# It reads the program back with the parser of examples/gcode_trim.
add_executable(profile_lines profile_lines.cpp ../gcode_trim/src/gcode.cpp)
target_include_directories(profile_lines PRIVATE ../gcode_trim/src)
target_link_libraries(profile_lines PRIVATE camclip_testsupport camclip camclip_flags)
