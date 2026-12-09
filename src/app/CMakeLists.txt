add_executable(sfs_app
    main.cpp
    viewer.cpp
)

target_include_directories(sfs_app PRIVATE ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(sfs_app PRIVATE sfs::core polyscope)

sfs_configure_target(sfs_app)

add_executable(sfs_export
    export_main.cpp
)

target_link_libraries(sfs_export PRIVATE sfs::core)

sfs_configure_target(sfs_export)

add_executable(sfs_run
    run_main.cpp
)

target_link_libraries(sfs_run PRIVATE sfs::core)

sfs_configure_target(sfs_run)
