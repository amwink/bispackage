# dep/CMakeLists.txt
# based on the setup described in https://martin-fieber.de/blog/basic-cpp-setup-with-dependency-management
#

# display all the warnings etc
set(CMAKE_MESSAGE_LOG_LEVEL DEBUG)
set(FETCHCONTENT_QUIET FALSE)
set(CMAKE_VERBOSE_MAKEFILE ON)
set(CMAKE_POLICY_VERSION_MINIMUM 3.5) # required for xtensor-fftw 

# Top-level option to suppress dev warnings in subprojects
option(SUPPRESS_SUBPROJECT_DEV_WARNINGS
       "Suppress CMake developer warnings in external projects" ON)
if(SUPPRESS_SUBPROJECT_DEV_WARNINGS)
  set(CMAKE_SUPPRESS_DEVELOPER_WARNINGS ON CACHE INTERNAL
      "Suppress dev warnings in subprojects")
endif()
  
# these are all for CAnaBIS, so that needs to be defined 
# here already (and expanded in canabis/CmakeLists.txt):
add_library(canabis INTERFACE)


# zlib and nifti_clib need to be shared libs,
# and nifti_clib needs to be zlib-aware
set ( BUILD_SHARED_LIBS         ON CACHE BOOL "" FORCE )  # use .dylib / .so / .dll
set ( HAVE_ZLIB                 ON CACHE BOOL "" FORCE )  # have .nii.gz support
set ( NIFTI_BUILD_APPLICATIONS  ON CACHE BOOL "" FORCE )  # application is a good test 
set ( USE_SYSTEM_ZLIB          OFF CACHE BOOL "" FORCE )  # Use our fetched zlib


# zlib -- required for nifti_clib
FetchContent_Declare(
  zlib
  GIT_REPOSITORY "https://github.com/madler/zlib.git"
  GIT_TAG v1.3.1
)
FetchContent_MakeAvailable(zlib)


# Nifti_clib -- required for canabis
FetchContent_Declare(
  nifti_clib
  GIT_REPOSITORY "https://github.com/NIFTI-Imaging/nifti_clib.git"
  GIT_TAG v3.0.0
)
FetchContent_MakeAvailable(nifti_clib)


# CImg - free image functionality, mainly for saving to BMP picture format
# some extra lines because this is not a compiled library - target must be made
FetchContent_Declare(
  cimg
  GIT_REPOSITORY "https://github.com/GreycLab/CImg.git"
  GIT_TAG v.3.6.0
)
FetchContent_MakeAvailable(cimg)

# CImg has no CMakeLists.txt → create an interface target
if (NOT TARGET cimg)
  add_library(cimg INTERFACE)
  target_include_directories(cimg INTERFACE
    $<BUILD_INTERFACE:${cimg_SOURCE_DIR}>
  )
endif()


# if configured correctly, nifti_clib pulls in zlib, znzlib and niftiio
target_link_libraries(canabis INTERFACE znz niftiio nifticdf nifti2 cimg)


# canabis relies on the xtensor stack, an easy
# way to modify multidimensional arrays in C++.
# The xtensor library and its dependencies, as well
# as the xtensor-based libraries that depend on it,
# are header-only and easily pulled from github:

# setting this to ON would make the xtl build tree
# much more 'complex' so to speak - we do not really
# use that, so we chose to save ourselves some bother
set ( ENABLE_XTL_COMPLEX OFF CACHE BOOL "" FORCE )  

# xtl
FetchContent_Declare(
  xtl 
  GIT_REPOSITORY https://github.com/xtensor-stack/xtl.git
  GIT_TAG 0.8.0       # release compatible with xtensor 0.27.0
)

# xsimd
FetchContent_Declare(
  xsimd
  GIT_REPOSITORY https://github.com/xtensor-stack/xsimd.git
  GIT_TAG 13.2.0      # release compatible with xtensor 0.27.0
)

FetchContent_MakeAvailable(xtl xsimd)

# Add the build directories to CMAKE_PREFIX_PATH (so that xtensor can find them)
list (APPEND CMAKE_PREFIX_PATH 
  ${xtl_BINARY_DIR}
  ${xsimd_BINARY_DIR}
)

# xtensor
FetchContent_Declare(
  xtensor
  GIT_REPOSITORY https://github.com/xtensor-stack/xtensor.git
  GIT_TAG 0.27.0
)

FetchContent_MakeAvailable(xtensor)

# Add the build directories to CMAKE_PREFIX_PATH (so that xtensor-{blas,fftw} can find them)
list (APPEND CMAKE_PREFIX_PATH 
    ${xtensor_BINARY_DIR}
  )

# Core headers (the rest may be linked already, depending on options)
target_link_libraries(canabis INTERFACE xtensor)


# Two dependencies that are non-optional but can be
# found on many systems external of canabis, are:
#  - the DCMTK libraries, for reading DICOM files
#  - Nils Lohmann's JSON library, for JSON file I/O

# dcmtk
find_package(DCMTK REQUIRED COMPONENTS ofstd oflog dcmdata dcmimgle)
target_link_libraries(canabis INTERFACE DCMTK::ofstd DCMTK::oflog DCMTK::dcmdata DCMTK::dcmimgle) 
# add other DCMTK components you actually use

# json
find_package(nlohmann_json REQUIRED)  # version optional
target_link_libraries(canabis INTERFACE nlohmann_json::nlohmann_json)


# performance of xtensor is increased by using
# system libraries OpenBLAS, FFTW and OpenMP

# system dependencies
option ( CANABIS_USE_BLAS   "Enable xtensor-blas support" ON )
option ( CANABIS_USE_FFTW   "Enable xtensor-fftw support" ON )
option ( CANABIS_USE_OPENMP "Enable OpenMP support"       ON )
option ( CANABIS_USE_OPENIM "Enable OpenImageIO support"  ON )



if(CANABIS_USE_BLAS)

  find_package(BLAS)
  find_package(LAPACK)
  
  if(NOT BLAS_FOUND OR NOT LAPACK_FOUND)
    message(STATUS "BLAS/LAPACK not found — disabling BLAS support")
    set(CANABIS_USE_BLAS OFF)
  endif()

endif()
  
if(CANABIS_USE_BLAS)

  # xtensor-blas
  FetchContent_Declare(
    xtensor_blas
    GIT_REPOSITORY https://github.com/xtensor-stack/xtensor-blas.git
    GIT_TAG 0.23.0      # release compatible with xtensor 0.27.0
  )
  FetchContent_MakeAvailable(xtensor_blas)

  # link the exported target, not the repo variable name!
  target_link_libraries ( canabis INTERFACE xtensor-blas BLAS::BLAS LAPACK::LAPACK )

  target_compile_definitions(canabis INTERFACE XTENSOR_USE_BLAS )

endif()



if(CANABIS_USE_FFTW)
  
  # cmake/FindFFTW.cmake
  # Compatibility layer for xtensor-fftw
  find_package(FFTW3)

  if(NOT FFTW3_FOUND)
    message(STATUS "FFTW3 not found — disabling FFTW support")
    set(CANABIS_USE_FFTW OFF)
  endif()

endif()
  
if(CANABIS_USE_FFTW)

  if(NOT TARGET FFTW::fftw)
    add_library(FFTW::fftw INTERFACE IMPORTED)
    target_link_libraries(FFTW::fftw INTERFACE FFTW3::fftw3)
  endif()
  
  if(NOT TARGET FFTW::fftwf)
    add_library(FFTW::fftwf INTERFACE IMPORTED)
    target_link_libraries(FFTW::fftwf INTERFACE FFTW3::fftw3f)
  endif()
  
  set(FFTW_FOUND TRUE)
  
  if(TARGET FFTW3::fftw3)
    message(STATUS "FFTW3::fftw target EXISTS")
  else()
    message(STATUS "FFTW3::fftw target DOES NOT EXIST")
  endif()

  if(TARGET FFTW3::fftw3f)
      message(STATUS "FFTW3::fftwf target EXISTS")
  else()
      message(STATUS "FFTW3::fftwf target DOES NOT EXIST")
  endif()
  if(TARGET FFTW::fftw)
      message(STATUS "FFTW::fftw target EXISTS")
  else()
      message(STATUS "FFTW::fftw target DOES NOT EXIST")
  endif()

  if(TARGET FFTW::fftwf)
      message(STATUS "FFTW::fftwf target EXISTS")
  else()
      message(STATUS "FFTW::fftwf target DOES NOT EXIST")
  endif()

  # Link only the include directories from xtensor-fftw, not the target itself
  target_link_libraries(canabis INTERFACE
    FFTW3::fftw3
    FFTW3::fftw3f
  )

  # xtensor-fftw
  FetchContent_Declare(
    xtensor_fftw
    GIT_REPOSITORY https://github.com/xtensor-stack/xtensor-fftw.git
    GIT_TAG 0.2.6       # release compatible with xtensor 0.27.0
  )

  FetchContent_Populate(xtensor_fftw)

  # patch header paths for newer xtensor (necessary for some xtensor/xtensor-fftw combinations
  file(GLOB_RECURSE XFFTW_HEADERS
    "${xtensor_fftw_SOURCE_DIR}/include/xtensor-fftw/basic.hpp")
  
  foreach(header ${XFFTW_HEADERS})
    file(READ ${header} CONTENT)
    # simple replacements
    string(REPLACE "xtensor/xarray.hpp" "xtensor/containers/xarray.hpp" CONTENT "${CONTENT}")
    string(REPLACE "xtensor/xcomplex.hpp" "xtensor/misc/xcomplex.hpp" CONTENT "${CONTENT}")
    string(REPLACE "xtensor/xeval.hpp" "xtensor/core/xeval.hpp" CONTENT "${CONTENT}")
    file(WRITE ${header} "${CONTENT}")
  endforeach()
  
  add_subdirectory(
    ${xtensor_fftw_SOURCE_DIR}
    ${xtensor_fftw_BINARY_DIR}
  )
  
  # But add xtensor-fftw's include directories
  target_include_directories(canabis INTERFACE
    ${xtensor-fftw_SOURCE_DIR}/include
  )

  target_compile_definitions(canabis INTERFACE
          XTENSOR_USE_FFTW
  )

endif()


# Use openMP if it is found but
# QUIET - do not quit if it is not
if(CANABIS_USE_OPENMP)
  
  find_package(OpenMP QUIET)
  
  if (NOT OpenMP_CXX_FOUND)
    
    message(WARNING "OpenMP requested but not found; continuing without it.")
    set(CANABIS_USE_OPENMP OFF)    

    if (APPLE)
      message(STATUS
	"OpenMP not found with AppleClang. On macOS, install it with:\n"
	"  brew install libomp\n"
	"and re-run CMake with:\n"
	"  -DCMAKE_PREFIX_PATH=$(brew --prefix libomp)\n"
	"or set OPENMP_ROOT to that prefix."
      )
      # You can choose to hard-error here instead:
      # message(FATAL_ERROR "OpenMP requested but not found")
    endif()
    
  endif()
  
endif()

if(CANABIS_USE_OPENMP)
  
  target_link_libraries(canabis INTERFACE OpenMP::OpenMP_CXX)
  target_compile_definitions(canabis INTERFACE CANANBIS_USE_OPENMP)

endif()



if (CANABIS_USE_OPENIM)

  find_package(OpenImageIO)
  
  if (NOT OpenImageIO_FOUND)
    
    message(STATUS "OpenImageIO not found - building without PNG/image support")
    set(CANABIS_USE_OPENIM OFF)    

  endif()

endif()

    
if (CANABIS_USE_OPENIM)
  
    message(STATUS "OpenImageIO found - enabling image I/O support")
    target_link_libraries(canabis INTERFACE OpenImageIO::OpenImageIO)
    
    # Force the option BEFORE fetching
    set(HAVE_OIIO ON CACHE INTERNAL "")
    
    FetchContent_Declare(
            xtensor_io
            GIT_REPOSITORY https://github.com/xtensor-stack/xtensor-io.git
            GIT_TAG 0.13.0
    )

    FetchContent_MakeAvailable(xtensor_io)
    target_link_libraries(canabis INTERFACE xtensor-io)

endif()
