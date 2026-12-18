# Example (prototype): fit lines and arcs to the dense polylines of a DXF; see README.md.
add_executable(fit_arcs fit_arcs.cpp)
target_link_libraries(fit_arcs PRIVATE camclip_testsupport camclip camclip_flags)
target_compile_definitions(fit_arcs PRIVATE
    CAMCLIP_FIT_TEMPLATE="${CMAKE_CURRENT_SOURCE_DIR}/page.html")
