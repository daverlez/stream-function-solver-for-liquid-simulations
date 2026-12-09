add_library(sfs_core STATIC
    diagnostics.cpp
    fluid_state.cpp
    rigid_body.cpp
    simulation.cpp
    stages.cpp
    visualization.cpp
    grid/extrapolation.cpp
    grid/sampling.cpp
    io/mesh_export.cpp
    io/ply.cpp
    io/recording.cpp
    operators/operators.cpp
    projection/mic_preconditioner.cpp
    projection/pressure_projector.cpp
    projection/stream_function_projection.cpp
    scenes/scene.cpp
    surface/level_set.cpp
    surface/particle_surf.cpp
    surface/narrow_particle_surf.cpp
    surface/semi_lagr_surf.cpp
    surface/surface_mesh.cpp
    transport/semi_lagrangian.cpp
    transport/flip.cpp
    transport/narrow_band_flip.cpp
    geometry/mesh_sdf.cpp
)
add_library(sfs::core ALIAS sfs_core)

target_include_directories(sfs_core PUBLIC ${PROJECT_SOURCE_DIR}/include)
target_compile_features(sfs_core PUBLIC cxx_std_20)
target_compile_definitions(sfs_core PRIVATE SFS_SOURCE_DIR="${PROJECT_SOURCE_DIR}")
target_link_libraries(sfs_core PUBLIC Eigen3::Eigen TBB::tbb)
target_link_libraries(sfs_core PRIVATE igl::core)

sfs_configure_target(sfs_core)
