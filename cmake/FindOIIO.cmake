# FindOIIO.cmake - Shim to make OpenImageIO's config work with xtensor-io's expectations

find_package(OpenImageIO QUIET)

if(OpenImageIO_FOUND)
    set(OIIO_FOUND TRUE)
    set(OIIO_INCLUDE_DIR ${OpenImageIO_INCLUDE_DIRS})
    set(OIIO_LIBRARIES OpenImageIO::OpenImageIO)
    
    # Create an alias if needed
    if(NOT TARGET OIIO::OIIO)
        add_library(OIIO::OIIO ALIAS OpenImageIO::OpenImageIO)
    endif()
endif()

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(OIIO DEFAULT_MSG OpenImageIO_FOUND)
