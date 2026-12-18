# Example: CamClip against Clipper2 on clipping open arc toolpaths. Built only when the
# Clipper2 oracle is available (CAMCLIP_FETCH_CLIPPER2 or CAMCLIP_CLIPPER2_DIR); see README.md.
add_executable(clip_vs_clipper2 clip_vs_clipper2.cpp)
target_link_libraries(clip_vs_clipper2 PRIVATE camclip_clipper_oracle camclip camclip_flags)
target_compile_definitions(clip_vs_clipper2 PRIVATE
    CAMCLIP_EXAMPLE_TEMPLATE="${CMAKE_CURRENT_SOURCE_DIR}/page.html")
