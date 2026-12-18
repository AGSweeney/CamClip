# Example: split a three-turn descending helix at a level, measure both pieces and recover the
# original without tessellation; see README.md. It runs as the test example_helix_split.
add_executable(helix_split helix_split.cpp)
target_link_libraries(helix_split PRIVATE camclip camclip_flags)
add_test(NAME example_helix_split COMMAND helix_split)
set_tests_properties(example_helix_split PROPERTIES LABELS example TIMEOUT ${camclip_timeout_900})
