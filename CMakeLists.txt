cmake_minimum_required(VERSION 3.25...4.0)

project(StreamFunctionSolver
    VERSION 0.1.0
    DESCRIPTION "Stream function solver for liquid simulations (Ando, Thuerey, Wojtan 2015)"
    LANGUAGES C CXX)

option(SFS_BUILD_APP "Build the interactive viewer (Polyscope + ImGui)" ON)
option(SFS_BUILD_TESTS "Build the unit tests (GoogleTest)" ${PROJECT_IS_TOP_LEVEL})
option(SFS_WARNINGS_AS_ERRORS "Treat compiler warnings as errors" OFF)
option(SFS_ENABLE_SANITIZERS "Build with AddressSanitizer + UndefinedBehaviorSanitizer" OFF)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE RelWithDebInfo CACHE STRING "Build type" FORCE)
    set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS Debug Release RelWithDebInfo MinSizeRel)
endif()

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_CXX_SCAN_FOR_MODULES OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${PROJECT_BINARY_DIR}/bin)
set(CMAKE_LIBRARY_OUTPUT_DIRECTORY ${PROJECT_BINARY_DIR}/lib)
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY ${PROJECT_BINARY_DIR}/lib)

list(APPEND CMAKE_MODULE_PATH ${PROJECT_SOURCE_DIR}/cmake)
include(TargetDefaults)
include(Dependencies)

add_subdirectory(src/core)

if(SFS_BUILD_APP)
    add_subdirectory(src/app)
endif()

if(SFS_BUILD_TESTS)
    enable_testing()
    add_subdirectory(tests)
endif()
