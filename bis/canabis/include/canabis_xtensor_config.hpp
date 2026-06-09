#pragma once

// Now safe to include functionality
#include <xtensor/containers/xarray.hpp>
#include <xtensor/containers/xadapt.hpp>
#include <xtensor/containers/xfixed.hpp>
#include <xtensor/misc/xsort.hpp>
#include <xtensor/views/xview.hpp>
#include <xtensor/io/xio.hpp>

// ---- optional backends
#include <xtensor-fftw/basic.hpp>
#include <xtensor-blas/xlinalg.hpp>
