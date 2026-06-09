# sourced by the CMakeLists.txt file in the parent directory of build
add_executable		( probis src/probis.cpp			)

# make zip.h available and enable linking
find_package ( libzip REQUIRED )

# add the binary tree to the search path for include files
# so that we will find TutorialConfig.h
target_include_directories	( probis PUBLIC
				  /usr/include/nifti
				  ${CMAKE_SOURCE_DIR}/canabis/include
				  ${PARENT_DIR}/xtensor-stack/xtensor-blas/include
				  "${PROJECT_BINARY_DIR}"
                           	  "${EXTRA_INCLUDES}"
                           	)

# link the probis executable to the canabis library
target_link_libraries 	( probis PRIVATE canabis libzip::zip )

