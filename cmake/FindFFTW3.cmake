# cmake/FindFFTW3.cmake
#
# Finder for FFTW3 (double + float).
# Works on macOS (Homebrew, which installs FFTW3Config.cmake),
# and Linux (where only headers/libs are installed, no config).
#
# Provides:
#   FFTW3::fftw3   - double precision
#   FFTW3::fftw3f  - single precision
#
# Also sets FFTW_FOUND to TRUE for compatibility.

message(STATUS "=== FindFFTW3.cmake is being called ===")
include(FindPackageHandleStandardArgs)

# Guard: if the imported targets already exist, bail out
if(TARGET FFTW3::fftw3 AND TARGET FFTW3::fftw3f)
    message(STATUS "=== FFTW3 targets already exist, returning early ===")
    set(FFTW3_FOUND TRUE)
    set(FFTW_FOUND TRUE)
    return()
endif()

# --- Try official CMake config first (Homebrew, some distros) ---
message(STATUS "=== Looking for FFTW3 CONFIG ===")
find_package(FFTW3 CONFIG QUIET)
if(FFTW3_FOUND)
    message(STATUS "=== Found FFTW3 CONFIG, creating targets from variables ===")
    
    # The Homebrew config doesn't create targets, so we need to make them
    if(NOT TARGET FFTW3::fftw3)
        # Find the actual library files
        find_library(FFTW_DOUBLE_LIB NAMES fftw3 HINTS ${FFTW3_LIBRARY_DIRS})
        find_library(FFTW_FLOAT_LIB NAMES fftw3f HINTS ${FFTW3_LIBRARY_DIRS})
        
        message(STATUS "Creating FFTW3::fftw3 from ${FFTW_DOUBLE_LIB}")
        message(STATUS "Creating FFTW3::fftw3f from ${FFTW_FLOAT_LIB}")
        
        add_library(FFTW3::fftw3 UNKNOWN IMPORTED GLOBAL)
        set_target_properties(FFTW3::fftw3 PROPERTIES
            IMPORTED_LOCATION "${FFTW_DOUBLE_LIB}"
            INTERFACE_INCLUDE_DIRECTORIES "${FFTW3_INCLUDE_DIRS}")
            
        add_library(FFTW3::fftw3f UNKNOWN IMPORTED GLOBAL)
        set_target_properties(FFTW3::fftw3f PROPERTIES
            IMPORTED_LOCATION "${FFTW_FLOAT_LIB}"
            INTERFACE_INCLUDE_DIRECTORIES "${FFTW3_INCLUDE_DIRS}")
    endif()
    
    set(FFTW_FOUND TRUE)
    return()
endif()
  
# --- Manual search (Linux fallback) ---
message(STATUS "=== Doing manual FFTW3 search ===")
find_path(FFTW_INCLUDE_DIR fftw3.h)
find_library(FFTW_DOUBLE_LIB NAMES fftw3)
find_library(FFTW_FLOAT_LIB  NAMES fftw3f)

message(STATUS "FFTW_INCLUDE_DIR: ${FFTW_INCLUDE_DIR}")
message(STATUS "FFTW_DOUBLE_LIB: ${FFTW_DOUBLE_LIB}")
message(STATUS "FFTW_FLOAT_LIB: ${FFTW_FLOAT_LIB}")

find_package_handle_standard_args(FFTW3
    REQUIRED_VARS FFTW_INCLUDE_DIR FFTW_DOUBLE_LIB FFTW_FLOAT_LIB)

if(FFTW3_FOUND)
    message(STATUS "=== Creating FFTW3 imported targets ===")
    add_library(FFTW3::fftw3 UNKNOWN IMPORTED GLOBAL)
    set_target_properties(FFTW3::fftw3 PROPERTIES
        IMPORTED_LOCATION "${FFTW_DOUBLE_LIB}"
        INTERFACE_INCLUDE_DIRECTORIES "${FFTW_INCLUDE_DIR}")

    add_library(FFTW3::fftw3f UNKNOWN IMPORTED GLOBAL)
    set_target_properties(FFTW3::fftw3f PROPERTIES
        IMPORTED_LOCATION "${FFTW_FLOAT_LIB}"
        INTERFACE_INCLUDE_DIRECTORIES "${FFTW_INCLUDE_DIR}")

    set(FFTW_FOUND TRUE)
    message(STATUS "=== FFTW3 imported targets created ===")
endif()
