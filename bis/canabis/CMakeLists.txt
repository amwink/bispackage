# bis/canabis/CMakeLists.txt
# based on the setup described in https://martin-fieber.de/blog/basic-cpp-setup-with-dependency-management

# sourced by the CMakeLists.txt file in the parent directory (bis)
# the project root CMakeLists.txt refers to that,
# library/app directories are referred from here.              (CMAKE_CURRENT_SOURCE_DIR)

# src/some_library/CMakeLists.txt
set(NAME "canabis")

# include the settings from the top level
include(${PROJECT_SOURCE_DIR}/cmake/StaticAnalyzers.cmake)

# add the library source from the subdirectory
# add_library                   ( ${NAME} SHARED ) # already done in ${PROJECT_SOURCE_DIR}/dep

# add the binary tree to the search path for include files
# (any library that includes canabis will be able to find them)
target_include_directories(${NAME} INTERFACE
        $<BUILD_INTERFACE:
        ${CMAKE_CURRENT_SOURCE_DIR}/include
        $<INSTALL_INTERFACE:include>
)

target_compile_definitions(canabis INTERFACE
        XTENSOR_USE_FFTW
        XTENSOR_USE_BLAS
)
