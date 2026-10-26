add_executable(sfs_app
    main.cpp
    viewer.cpp
)

target_include_directories(sfs_app PRIVATE ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(sfs_app PRIVATE sfs::core polyscope)

sfs_configure_target(sfs_app)
