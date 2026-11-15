add_library(sfs_core STATIC
    grid/extrapolation.cpp
    grid/sampling.cpp
    operators/operators.cpp
    scenes/scene.cpp
    diagnostics.cpp
    fluid_state.cpp
    mesh_export.cpp
    ply.cpp
    recording.cpp
    simulation.cpp
    stages.cpp
    transport/semi_lagrangian.cpp
    projection/pressure_projector.cpp
        surface/semi_lagr_surf.cpp
    surface/level_set.cpp
    surface/surface_mesh.cpp
)
add_library(sfs::core ALIAS sfs_core)

target_include_directories(sfs_core PUBLIC ${PROJECT_SOURCE_DIR}/include)
target_compile_features(sfs_core PUBLIC cxx_std_20)
target_link_libraries(sfs_core PUBLIC Eigen3::Eigen TBB::tbb)

sfs_configure_target(sfs_core)
