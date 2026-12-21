# Example (experimental API): the medial axis of a pocket, its necks, the parts a tool reaches, and a drawing; see
# README.md. It runs as the test example_medial_axis.
add_executable(medial_axis medial_axis.cpp)
target_link_libraries(medial_axis PRIVATE camclip camclip_flags)
add_test(NAME example_medial_axis COMMAND medial_axis)
set_tests_properties(example_medial_axis PROPERTIES LABELS example TIMEOUT ${camclip_timeout_900})
