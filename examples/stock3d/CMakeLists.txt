# Example: the release fixtures (a disc of stock cut by two programs of plain numeric moves,
# concentric and offset, in both orders) against their closed forms, and the failure handling
# of the replay and the cut; see README.md. It runs as the test example_stock3d.
add_executable(stock3d stock3d.cpp)
target_link_libraries(stock3d PRIVATE camclip camclip_flags)
add_test(NAME example_stock3d COMMAND stock3d)
set_tests_properties(example_stock3d PROPERTIES LABELS example TIMEOUT ${camclip_timeout_900})
# The experimental bounded cuts of ramps and helices (camclip/experimental/ramp3.h).
add_test(NAME example_stock3d_bounded COMMAND stock3d bounded)
set_tests_properties(example_stock3d_bounded PROPERTIES LABELS example TIMEOUT ${camclip_timeout_900})
