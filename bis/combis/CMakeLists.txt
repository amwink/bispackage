# bis/combis/CMakeLists.txt

add_executable( combis src/combis.cpp )

find_package( libzip REQUIRED )

target_include_directories( combis PUBLIC
    /usr/include/nifti
    ${CMAKE_SOURCE_DIR}/canabis/include
    ${PARENT_DIR}/xtensor-stack/xtensor-blas/include
    "${PROJECT_BINARY_DIR}"
    "${EXTRA_INCLUDES}"
)

target_link_libraries( combis PRIVATE canabis libzip::zip )