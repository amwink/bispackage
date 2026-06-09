# cmake/StaticAnalyzers.cmake
# based on the setup described in https://martin-fieber.de/blog/basic-cpp-setup-with-dependency-management
#

# Assume clang-tidy is defined by CMakePresets.json
if (NOT RELEASE)
  if(DEFINED CMAKE_CXX_CLANG_TIDY AND NOT CMAKE_CXX_CLANG_TIDY STREQUAL "")
    message(WARNING "clang-tidy requested but not set in preset.")
    if (CMAKE_HOST_SYSTEM_NAME STREQUAL "Darwin")
      message(WARNING "Use 'debug-macos' preset for proper clang-tidy setup on macOS.")
    endif()
  else()
    message(STATUS "Using clang-tidy: ${CMAKE_CXX_CLANG_TIDY}")
  endif()

  # Optional sanitizer flags
  message(STATUS "Using address sanitizer")
  set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -O0 -fsanitize=address -g")
endif ()
