#ifndef BISIMAGE_MATHS_HPP_INCLUDED
#define BISIMAGE_MATHS_HPP_INCLUDED

/* Much of the basic 2/3/4D matrix/vector maths
 * in this header is inspired by Linas Vepstas'
 * https://fossies.org/linux/gle/src/vvector.h
 *
 * These classes are a middle ground between the
 * speed of #define directives and the flexibility
 * of class definitions.
 *
 *
 *
 * To request more functionality, contact
 * Alle Meije Wink, mail: a.m.wink@gmail.com
 *
 */


#include <canabis_xtensor_config.hpp>


namespace bis {
    /*
 * aliases for 2-, 3- and 4-dimensional vectors
 * using xtensor, see https://xtensor.readthedocs.io
 *
 */
    template < typename T >
    using v12 = xt::xtensor_fixed < T, xt::xshape < 1, 2 >
    ,
    xt::layout_type::row_major
    >;
    template < typename T >
    using v21 = xt::xtensor_fixed < T, xt::xshape < 2, 1 >
    ,
    xt::layout_type::row_major
    >;

    template < typename T >
    using v13 = xt::xtensor_fixed < T, xt::xshape < 1, 3 >
    ,
    xt::layout_type::row_major
    >;
    template < typename T >
    using v31 = xt::xtensor_fixed < T, xt::xshape < 3, 1 >
    ,
    xt::layout_type::row_major
    >;

    template < typename T >
    using v14 = xt::xtensor_fixed < T, xt::xshape < 1, 4 >
    ,
    xt::layout_type::row_major
    >;
    template < typename T >
    using v41 = xt::xtensor_fixed < T, xt::xshape < 4, 1 >
    ,
    xt::layout_type::row_major
    >;

    template < typename T >
    using m22 = xt::xtensor_fixed < T, xt::xshape < 2, 2 >
    ,
    xt::layout_type::row_major
    >;

    template < typename T >
    using m33 = xt::xtensor_fixed < T, xt::xshape < 3, 3 >
    ,
    xt::layout_type::row_major
    >;

    template < typename T >
    using m44 = xt::xtensor_fixed < T, xt::xshape < 4, 4 >
    ,
    xt::layout_type::row_major
    >;


    /* templated signum function
 *
 *
 */
    template < typename T >
    T signum ( T x ) {
        if ( x > 0 )
            return 1;
        if ( x < 0 )
            return -1;
        return x;
    }


    /** \brief gauss samples the gauss curve
 *
 * given a position x and a width sigma
 */
    template < typename T >
    inline T gauss ( T sigma, T x ) {
        T expVal  = -.5 * pow ( x / sigma, 2 );
        T divider = sqrt ( 2 * M_PI * pow ( sigma, 2 ) );
        return ( 1 / divider ) * exp ( expVal );
    }


    /** \brief gausskernel in a vector
 *
 * length of the vector is 3.5 * sigma on either side
 * (gauss is .001 at 3.460871782016046838 times sigma)
 * also possible: 5.1 * sigma
 * (gauss is 10^-6 at 5.07869511287291208 times sigma)
 */
    template < typename T >
    std::vector < T > gausskernel ( T sigma ) {
        double
            limit = 3.5;
        std::vector < T >
            out ( 1 + 2 * ( unsigned ) ceil ( sigma * limit ) );

        // update limit as the 1st value on the x axis
        limit = -ceil ( sigma * limit );

        // fill the Gaussian vector, whilst updating the x axis
        for ( size_t i = 0; i < out.size(); i++ )
            out [ i ] = gauss < T > ( sigma, limit++ );

        return out;
    }


    /** \brief owfilter() returns an orthogonal wavelet filter given its name
 *
 * Filter is returned as a std::vector of doubles.
 * Only the scaling filter h is given. The wavelet
 * filter g is the QMF of h.
 */
    std::vector < double > owfilter ( const std::string name ) {
        // currently the orthogonal wavelet filters available are:
        // "Haar" and Daubechies2"

        std::vector < double > out;
        const double           sq2 = sqrt ( 2 );

        if ( name == "Daubechies2" ) { // Daubechies 4-tap filter (2 vanishing moments)
            const double sq3 = sqrt ( 3 );
            const double f2  = 4 * sq2;
            out              = { ( 1 + sq3 ) / f2 , ( 3 + sq3 ) / f2 , ( 3 - sq3 ) / f2 , ( 1 - sq3 ) / f2 };
        } else {
            out = { sq2 , sq2 }; // Haar filter
        }

        return out;
    }
} // namespace bis

#endif // BISIMAGE_MATHS_HPP_INCLUDED
