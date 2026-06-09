# cmake/UniversalAppleBuild.cmake

# Generate universal executable for Apple hardware.
# Needs to run before `project()`, so leave it where it is
if (APPLE AND RELEASE)
  set(CMAKE_OSX_ARCHITECTURES "arm64;x86_64" CACHE STRING "")
endif ()
