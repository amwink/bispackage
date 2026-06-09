# CMakeLists.txt
# based on the setup described in https://martin-fieber.de/blog/basic-cpp-setup-with-dependency-management
#
# to build COMPLETLY from scratch:
#
# in general:
#
# Debug:
# configure
#  cmake --preset=debug --fresh # (fresh == from scratch!)
# build 
#  cmake --build --preset=build-debug
#
# Release:
# configure
#  cmake --preset=release --fresh # (fresh == from scratch!)
# build
#  cmake --build --preset=build-release
#

cmake_minimum_required(VERSION 3.24) # for FETCHCONTENT_TRY_FIND_PACKAGE
set(CMAKE_POLICY_DEFAULT_CMP0135 NEW)

# use a cross-platform FFTW3 finder
# - the Ubuntu package does not supplu CMake files
# - windows relies on the FFTW3_ROOT variable
# this finder is in the cmake subdirectory from here
list(APPEND CMAKE_MODULE_PATH "${CMAKE_SOURCE_DIR}/cmake")

include(cmake/UniversalAppleBuild.cmake)
include(cmake/StandardProjectSettings.cmake)

project(
  bis
  DESCRIPTION "Brain Image Statistics: doing image analysis in C++"
  LANGUAGES C CXX )

# Common compile definitions
add_compile_definitions(ROOTDIR="${CMAKE_SOURCE_DIR}")

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# --- Clean environment flags for Clang ---
if(CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
    # Ignore inherited CXXFLAGS/CFLAGS that GCC users might have set
    set(CMAKE_CXX_FLAGS_INIT "-march=native" CACHE STRING "CXX Flags for Clang" FORCE)
    set(CMAKE_C_FLAGS_INIT   "-march=native" CACHE STRING "C Flags for Clang" FORCE)
  endif()
  
if(DEFINED ENV{ENABLE_CLANG_TIDY})
    if("$ENV{ENABLE_CLANG_TIDY}" STREQUAL "1")
        set(CMAKE_CXX_CLANG_TIDY "clang-tidy")
    else()
        set(CMAKE_CXX_CLANG_TIDY "")
    endif()
else()
    set(CMAKE_CXX_CLANG_TIDY "")
endif()

# use FetchContent to get the dependencies
set(FETCHCONTENT_UPDATES_DISCONNECTED ON CACHE BOOL "" FORCE)
set(FETCHCONTENT_QUIET OFF)
set(FETCHCONTENT_BASE_DIR
    ${CMAKE_BINARY_DIR}/_deps
    CACHE PATH "" FORCE
)
include(FetchContent)

# Link project_warnings as "library" to use the warnings
# specified in CompilerWarnings.cmake.
add_library(project_warnings INTERFACE)
include(cmake/CompilerWarnings.cmake)
set_project_warnings(project_warnings)

# satisfy the dependencies
add_subdirectory(dep)

# now build the libraries and programs themselves
add_subdirectory(bis)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  message(FATAL_ERROR "CMAKE_BUILD_TYPE not set. Use presets (--preset={debug,release}) or pass -DCMAKE_BUILD_TYPE.")
endif()

message(STATUS "Compiler: ${CMAKE_CXX_COMPILER}")
message(STATUS "Build type: ${CMAKE_BUILD_TYPE}")
message(STATUS "Prefix path: ${CMAKE_PREFIX_PATH}")
