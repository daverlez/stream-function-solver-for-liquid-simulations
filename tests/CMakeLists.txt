include(GoogleTest)

add_executable(sfs_tests
    core/test_diagnostics.cpp
    core/test_extrapolation.cpp
    core/test_fluid_state.cpp
    core/test_flip.cpp
    core/test_level_set.cpp
    core/test_mac_grid.cpp
    core/test_mesh_export.cpp
    core/test_operators.cpp
    core/test_ply.cpp
    core/test_pressure_projector.cpp
    core/test_recording.cpp
    core/test_rigid_body.cpp
    core/test_sampling.cpp
    core/test_scene.cpp
    core/test_simulation.cpp
    core/test_stream_function_projector.cpp
    core/test_surface_mesh.cpp
)

target_link_libraries(sfs_tests PRIVATE sfs::core GTest::gtest_main)

sfs_configure_target(sfs_tests)
gtest_discover_tests(sfs_tests)
