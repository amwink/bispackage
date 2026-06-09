# cmake/StandardProjectSettings.cmake
# based on the setup described in https://martin-fieber.de/blog/basic-cpp-setup-with-dependency-management
#

# These are now handled via CMakePresets.json
# - CMAKE_BUILD_TYPE
# - CMAKE_EXPORT_COMPILE_COMMANDS
# - CMAKE_CXX_COMPILER_LAUNCHER

option(DEBUG "Enable debug statements" OFF)
if (DEBUG)
  add_compile_definitions(APP_DEBUG APP_ENABLE_ASSERTS APP_PROFILE)
endif()
