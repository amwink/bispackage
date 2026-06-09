# cmake/FindFFTW.cmake
#
# Compatibility shim for xtensor-fftw.
# Delegates to FindFFTW3.cmake and defines FFTW:: aliases.

find_package(FFTW3 REQUIRED COMPONENTS FLOAT DOUBLE)

if(NOT TARGET FFTW::FFTW)
    add_library(FFTW::FFTW INTERFACE IMPORTED)
    target_link_libraries(FFTW::FFTW INTERFACE FFTW3::fftw3)
endif()

if(NOT TARGET FFTW::FFTWf)
    add_library(FFTW::FFTWf INTERFACE IMPORTED)
    target_link_libraries(FFTW::FFTWf INTERFACE FFTW3::fftw3f)
endif()

set(FFTW_FOUND TRUE)
