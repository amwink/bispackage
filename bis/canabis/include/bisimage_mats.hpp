#ifndef BISIMAGE_ALG_HPP_INCLUDED
#define BISIMAGE_ALG_HPP_INCLUDED

/* Much of the basic 2/3/4D matrix/vector maths
 * in this header is inspired by Linas Vepstas'
 * https://fossies.org/linux/gle/src/vvector.h
 *
 * These classes are a middle ground between the
 * speed of #define directives and the flexibility
 * of class definitions.
 *
 * To request more functionality, contact
 * Alle Meije Wink, mail: a.m.wink@gmail.com
 *
 */

#include<vector>
#include<cmath>
#include<cfloat>
#include<ranges>
#include<climits>
#include<cassert>
#include<numeric>
#include<iostream>
#include<algorithm>

#include "bisimage_mats.hpp"


namespace bis {
    /* Vectors and matrices in 2 dimensions
 *
 * For manipulating 2-dimensional (2D) coordinates, matrices and 2D
 * vectors, and their operations, are important tools. Examples are
 * operations on digital pictures or slices of a 3D scan. To access
 * and change such data, it is important to optimise the operations
 * that handle 2D images.
 */

    /* Vectors and matrices in 3 dimensions
 *
 * For manipulating 3-dimensional (3D) coordinates, 3D matrices and
 * vectors, and their operations, are important tools. Examples are
 * voxel (3D pixel) coordinates in an MRI scan. To access and change
 * data at locations in these scans, it is important to optimise the
 * operations that handle 3D image space.
 */

    /* Vectors and matrices in 4 dimensions
 *
 * An important application of 4-dimensional (4D) matrices and vectors
 * is the manipulation of homogeneous co-ordinates of 3D coordinates.
 * An affine transformation of a 3D vector cannot be represented in a
 * single 3D matrix. By extending the vector [x y z] to 4D [x y z 1].
 * Translations and perspective can then be expressed as matrix
 * multiplications.
 */


    // forward declarations
    template < class, unsigned >
    class vecN;
    template < class, unsigned >
    class matN;


    // eigenvalue and -vector
    template < typename T, unsigned S >
    struct ev {
        vecN < T, S > v;
        matN < T, S > m;
    };


    // store rotations
    typedef struct {
        double c;
        double s;
        double t;
    } rotation;


    template < typename T, unsigned S >
    class vecN {
        template < typename T2, unsigned S2 >
        friend std::ostream& operator<< ( std::ostream& out, const vecN < T2, S2 >& v );

        template < typename T2, unsigned S2 >
        friend std::istream& operator>> ( std::istream& in, vecN < T2, S2 >& v );

    protected:
        std::vector < T >
        data;
        unsigned
        sz = S;

    public:
        vecN (): data ( S )
        {};													// default constructor

        vecN ( T x, T y ): data ( S ) {
            data [ 0 ] = x;
            if ( S > 1 )
                data [ 1 ] = y;
        }								// constructor from 2 scalars

        vecN ( T x, T y, T z ): data ( S ) {
            data [ 0 ] = x;
            if ( S > 1 )
                data [ 1 ] = y;								// constructor from 3 scalars
            if ( S > 2 )
                data [ 2 ] = z;
        }


        vecN ( T x, T y, T z, T t ): data ( S ) {
            data [ 0 ] = x;
            if ( S > 1 )
                data [ 1 ] = y;
            if ( S > 2 )
                data [ 2 ] = z;
            if ( S > 3 )
                data [ 3 ] = t;
        }					// constructor from 4 scalars

        vecN ( T *xyz ): data ( S ) { std::copy_n ( xyz, S, data.begin() ); }								// constructor from pointer

        vecN ( std::initializer_list < T > l ): data ( S ) {
            auto R = ( S < l.size() ) ? S : l.size();
            std::copy_n ( l.begin(), R, data.begin() );
        }					        // constructor from initialiser list

        vecN ( const vecN < T, S >& rhs ): data ( S ) { std::copy_n ( rhs.data.begin(), S, data.begin() ); }						// copy constructor

        template < unsigned R >
        vecN < T, S > ( const vecN < T, R >& rhs ): data ( S ) {
            if ( S >= R )
                std::copy ( rhs.getdata()->begin(), rhs.getdata()->end(),
                            data.begin() );
        }			// copy from vec2/3 ( for vec3/4 )

        vecN& operator= ( const vecN& rhs ) {
            std::copy ( rhs.data.begin(), rhs.data.end(), data.begin() );				// assignment of vector
            return ( *this );
        }


        vecN& operator= ( T rhs ) {
            data = rhs;										// assignment of scalar
            return ( *this );
        }


        // passing on the [] operator for accessing elements
        T&       operator[] ( size_t offset ) { return data [ offset ]; }		// write access
        const T& operator[] ( size_t offset ) const { return data [ offset ]; }		// read  access

        // member function for doing the same inside the class
        T&       at ( size_t offset ) { return data.at ( offset ); }		// write access
        const T& at ( size_t offset ) const { return data.at ( offset ); }		// read  access

        // copy (part of) another vector
        template < unsigned R >
        void partfill ( vecN < T, R > rhs ) {										// into (part of) (*this)
            unsigned s = ( R < S ) ? R : S;										// only smallest size is usable
            std::copy_n ( rhs.data.begin(), s, data.begin() );
            return ( *this );
        }


        // fill with row from matrix
        template < unsigned R >
        void getrow ( matN < T, R > rhs, size_t row ) {								// into (part of) (*this)
            unsigned s = ( R < S ) ? R : S;										// only smallest size is usable
            for ( size_t i = 0; i < s; i++ )
                data [ i ] = rhs [ row ] [ i ];
            return ( *this );
        }


        // fill with row / column from matrix
        template < unsigned R >
        void getcol ( matN < T, R > rhs, size_t col ) {								// into (part of) (*this)
            unsigned s = ( R < S ) ? R : S;										// only smallest size is usable
            for ( size_t i = 0; i < s; i++ )
                data [ i ] = rhs [ i ] [ col ];
        }


        // (in) equality
        bool operator== ( vecN& v ) const { return ( data == v.data ); }			// equality
        bool operator!= ( vecN& v ) const { return ! ( ( *this ) == v ); }			// inequality

        // some vector computations
        T norm () const { return ( sqrt ( ( *this ) & ( *this ) ) ); } 				// norm: square root of inner product

        auto begin () noexcept { return data.begin(); }

        auto end () noexcept { return data.end(); }

        auto begin () const noexcept { return data.begin(); }

        auto end () const noexcept { return data.end(); }

        auto cbegin () const noexcept { return data.cbegin(); }

        auto cend () const noexcept { return data.cend(); }

        // return std::vector with coefficients
        unsigned                 size () const { return S; }										// size of data
        std::vector < T > *      getdata () { return &data; }								// data vector
        const std::vector < T > *getdata () const { return &data; }					// data vector

        // left += and + for elements and vectors
        const vecN < T, S >& operator+= ( const T& rhs ) {
            for ( size_t i = 0; i < S; i++ )
                data [ i ] += rhs;
            return ( *this );
        }


        template < typename U >
        const vecN < T, S >& operator+= ( const vecN < U, S >& rhs ) {
            for ( size_t i = 0; i < S; i++ )
                data [ i ] += rhs [ i ];
            return ( *this );
        }


        template < typename U >
        const vecN < T, S > operator+ ( const U& rhs ) const {
            auto out = ( *this );
            out      += rhs;
            return out;
        }


        // left -= and - for elements and vectors
        const vecN < T, S >& operator-= ( const T& rhs ) {
            for ( size_t i = 0; i < S; i++ )
                data [ i ] -= rhs;
            return ( *this );
        }


        template < typename U >
        const vecN < T, S >& operator-= ( const vecN < U, S >& rhs ) {
            for ( size_t i = 0; i < S; i++ )
                data [ i ] -= rhs [ i ];
            return ( *this );
        }


        template < typename U >
        const vecN < T, S > operator- ( const U& rhs ) const {
            auto out = ( *this );
            out      -= rhs;
            return out;
        }


        const vecN < T, S > operator- ( void ) const {
            auto out = ( *this );
            out      *= -1;
            return out;
        }


        // left *= and * for elements and vectors
        const vecN < T, S >& operator*= ( const T& rhs ) {
            for ( size_t i = 0; i < S; i++ )
                data [ i ] *= rhs;
            return ( *this );
        }


        template < typename U >
        const vecN < T, S >& operator*= ( const vecN < U, S >& rhs ) {
            for ( size_t i = 0; i < S; i++ )
                data [ i ] *= rhs [ i ];
            return ( *this );
        }


        // multiplication by scalar
        const vecN < T, S > operator* ( const T& rhs ) const {
            auto out = ( *this );
            out      *= rhs;
            return out;
        }


        // multiplication by vector
        template < typename U >
        const vecN < T, S > operator* ( const vecN < U, S >& rhs ) {
            auto out = ( *this );
            out      *= rhs;
            return out;
        }


        // in-place reciprocal (used by external function reciprocal(y) )
        void reciprocal_inplace () {
            std::transform ( data.begin(), data.end(), data.begin(), [] ( T e ) { return 1 / e; } );
        }


        // multiplication by matrix (if v is a row vector)
        template < typename U >
        vecN < T, S > operator* ( const matN < U, S >& m ) const {
            vecN < T, S > out;
            for ( size_t i = 0; i < S; i++ )		// column in m
                for ( size_t j = 0; j < S; j++ )	// column in (*this), row in m
                    out [ i ] += at ( j ) * m [ j ] [ i ];
            return out;
        }


        // multiplication by matrix cannot be done in-place, so *= uses * instead of vice versa
        template < typename U >
        vecN < T, S > operator*= ( const matN < U, S >& m ) {
            vecN < T, S > product = ( *this ) * m;
            std::copy ( product.data.begin(), product.data.end(), data.begin() );
            return ( *this );
        }


        // left /= and / for elements and vectors
        const vecN < T, S >& operator/= ( const T& rhs ) {
            for ( size_t i = 0; i < S; i++ )
                data [ i ] /= rhs;
            return ( *this );
        }


        template < typename U >
        const vecN < T, S >& operator/= ( const vecN < U, S >& rhs ) {
            for ( size_t i = 0; i < S; i++ )
                data [ i ] /= rhs [ i ];
            return ( *this );
        }


        template < typename U >
        const vecN < T, S > operator/ ( const U& rhs ) const {
            vecN < T, S > out ( *this );
            out /= rhs;
            return out;
        }


        // inner product (generalisation of dot product)
        T operator& ( const vecN < T, S >& v ) const { return std::inner_product ( data.begin(), data.end(), v.data.begin(), 0. ); }

        // cross product (exterior/wedge product in other than 3D but mostly used in 3D as cross product)
        vecN < T, S > operator^ ( const vecN < T, S >& v ) const {
            switch ( S ) {
                case ( 2 ): // exterior product
                    return vecN ( data [ 0 ] * v [ 1 ] - data [ 1 ] * v [ 0 ], 0 );
                    break;
                case ( 3 ): // cross product
                    return vecN ( data [ 1 ] * v [ 2 ] - data [ 2 ] * v [ 1 ],
                                  data [ 2 ] * v [ 0 ] - data [ 0 ] * v [ 2 ],
                                  data [ 0 ] * v [ 1 ] - data [ 1 ] * v [ 0 ] );
                    break;
                default:
                    std::cerr << "exterior / cross product only defined as scalar in 2D / 3D" << std::endl;
                    return ( *this );
            } // switch
        } // operator
    }; // class vecN

    // non-members of vecN for vecN
    template < typename T, unsigned S >
    std::ostream& operator<< ( std::ostream& out, const vecN < T, S >& v ) {
        out << "( ";
        for ( size_t i = 0; i < S; i++ ) {
            out << v.data [ i ];
            if ( i < ( S - 1 ) )
                out << ", ";
        }
        out << " )"; // use two ANSI backspace characters '\b' to overwrite final ", "
        return out;
    }


    template < typename T, unsigned S >
    std::istream& operator>> ( std::istream& in, vecN < T, S >& v ) {
        for ( size_t i = 0; i < S; i++ )
            in >> v.data [ i ];
        return in;
    }


    template < typename T, unsigned S >
    inline vecN < T, S > reciprocal ( vecN < T, S > y ) {
        y.reciprocal_inplace();
        return y;
    }


    // right +, -, * and / operators
    template < typename T, unsigned S >
    inline vecN < T, S > operator+ ( T x, vecN < T, S > y ) {
        return y + x;
    }


    template < typename T, unsigned S >
    inline vecN < T, S > operator* ( T x, vecN < T, S > y ) {
        return y * x;
    }


    template < typename T, unsigned S >
    inline vecN < T, S > operator- ( T x, vecN < T, S > y ) {
        return -y + x;
    }


    template < typename T, unsigned S >
    inline vecN < T, S > operator/ ( T x, vecN < T, S > y ) {
        return reciprocal ( y ) * x;
    }


    template < typename T, unsigned S >
    vecN < T, S > getrow ( matN < T, S > m, size_t r ) {
        vecN < T, S > out;
        out.getrow ( m, r );
        return out;
    }


    template < typename T, unsigned S >
    vecN < T, S > getcol ( matN < T, S > m, size_t c ) {
        vecN < T, S > out;
        out.getcol ( m, c );
        return out;
    }


    /* NxN matrix ( for N in 2,3,4 )
 *
 */

    template < typename T, unsigned S >
    class matN {
        template < typename T2, unsigned S2 >
        friend std::ostream& operator<< ( std::ostream& out, const matN < T2, S2 >& v );

        template < typename T2, unsigned S2 >
        friend std::istream& operator>> ( std::istream& in, matN < T2, S2 >& v );

    protected:
        std::vector < T >
        data;
        unsigned
        sz = S;

    public:
        matN (): data ( S * S )
        {};																	// default constructor
        matN ( T diag ): data ( S * S ) {
            if ( S )                                                          // 1 scalar: sets the diagonal to scalar
                for ( unsigned i = 0; i < S; i++ )
                    at ( i, i ) = diag;
        }


        matN ( T x0, T y0,													// constructor from  4 scalars
               T x1, T y1 ): data ( S * S ) {
            if ( S > 1 ) {
                at ( 0, 0 ) = x0;
                at ( 0, 1 ) = y0;
                at ( 1, 0 ) = x1;
                at ( 1, 1 ) = y1;
            }
        }


        matN ( T x0, T y0, T z0,
               T x1, T y1, T z1,
               T x2, T y2, T z2 ): data ( S * S ) {
            if ( S > 2 ) {														// constructor from 16 scalars
                at ( 0, 0 ) = x0;
                at ( 0, 1 ) = y0;
                at ( 0, 2 ) = z0;
                at ( 1, 0 ) = x1;
                at ( 1, 1 ) = y1;
                at ( 1, 2 ) = z1;
                at ( 2, 0 ) = x2;
                at ( 2, 1 ) = y2;
                at ( 2, 2 ) = z2;
            }
        }


        matN ( T x0, T y0, T z0, T t0,
               T x1, T y1, T z1, T t1,
               T x2, T y2, T z2, T t2,
               T x3, T y3, T z3, T t3 ): data ( S * S ) {
            if ( S > 3 ) {														// constructor from 16 scalars
                at ( 0, 0 ) = x0;
                at ( 0, 1 ) = y0;
                at ( 0, 2 ) = z0;
                at ( 0, 3 ) = t0;
                at ( 1, 0 ) = x1;
                at ( 1, 1 ) = y1;
                at ( 1, 2 ) = z1;
                at ( 1, 3 ) = t1;
                at ( 2, 0 ) = x2;
                at ( 2, 1 ) = y2;
                at ( 2, 2 ) = z2;
                at ( 2, 3 ) = t2;
                at ( 3, 0 ) = x3;
                at ( 3, 1 ) = y3;
                at ( 3, 2 ) = z3;
                at ( 3, 3 ) = t3;
            }
        }


        matN ( T *xyz ): data ( S * S ) { std::copy ( xyz, xyz + S * S, data.begin() ); }						// constructor from pointer

        matN ( std::initializer_list < T > l ): data ( S * S ) {
            auto R = ( S * S < l.size() ) ? S * S : l.size();
            std::copy_n ( l.begin(), R, data.begin() );
        }						// constructor from initialiser list

        matN ( const matN < T, S >& rhs ): data ( S * S ) { std::copy ( rhs.data.begin(), rhs.data.end(), data.begin() ); }	// copy constructor

        matN < T, S > operator= ( matN < T, S > rhs ) {
            std::copy ( rhs.data.begin(), rhs.data.end(), data.begin() );		// assignment
            return ( *this );
        }


        // passing on the [] operator for accessing 2D elements
        T *      operator[] ( const size_t offset ) { return &data [ S * offset ]; }		// write access
        const T *operator[] ( const size_t offset ) const { return &data [ S * offset ]; }		// read  access

        // same functionality for inside the class
        T&       at ( const size_t r, const size_t c ) { return data.at ( S * r + c ); } 		// write access
        const T& at ( const size_t r, const size_t c ) const { return data.at ( S * r + c ); }   	// read  access

        template < unsigned R >													    // copy (part of) another matrix
        void partfill ( matN < T, R > rhs ) {									        // into (part of) (*this)
            unsigned s = ( R < S ) ? R : S;										// only smallest size is usable
            for ( unsigned i = 0; i < s; i++ )
                for ( unsigned j = 0; j < s; j++ )
                    at ( i, j ) = rhs [ i ] [ j ];								    // using assignment and addressing
        }


        // fill row with vector
        template < unsigned R >
        void setrow ( vecN < T, R > rhs, size_t row ) {						            // into (part of) (*this)
            unsigned s = ( R < S ) ? R : S;										// only smallest size is usable
            for ( size_t i = 0; i < s; i++ )
                at ( row, i ) = rhs [ i ];
        }


        // fill column with vector
        template < unsigned R >
        void setcol ( vecN < T, R > rhs, size_t col ) {									// into (part of) (*this)
            unsigned s = ( R < S ) ? R : S;											// only smallest size is usable
            for ( size_t i = 0; i < s; i++ )
                at ( i, col ) = rhs [ i ];
        }


        // (in) equality
        bool operator== ( matN& v ) const { return ( data == v.data ); }

        bool operator!= ( matN& v ) const { return ! ( ( *this ) == v ); }

        auto begin () noexcept { return data.begin(); }

        auto end () noexcept { return data.end(); }

        auto begin () const noexcept { return data.begin(); }

        auto end () const noexcept { return data.end(); }

        auto cbegin () const noexcept { return data.cbegin(); }

        auto cend () const noexcept { return data.cend(); }

        // return std::vector with coefficients
        unsigned                 size () const { return S; }													// size of data
        std::vector < T > *      getdata () { return &data; }											// data vector
        const std::vector < T > *getdata () const { return &data; }								// data vector

        // left += and + for elements and matrices
        const matN < T, S >& operator+= ( const T& rhs ) {
            for ( size_t i = 0; i < S * S; i++ )
                data [ i ] += rhs;
            return ( *this );
        }


        template < typename U >
        const matN < T, S >& operator+= ( const matN < U, S >& rhs ) {
            for ( size_t i = 0; i < S * S; i++ )
                data [ i ] += rhs.data [ i ];
            return ( *this );
        }


        template < typename U >
        const matN < T, S > operator+ ( const U& rhs ) const {
            auto out = ( *this );
            out      += rhs;
            return out;
        }


        // left -= and - for elements and matrices
        const matN < T, S >& operator-= ( const T& rhs ) {
            for ( size_t i = 0; i < S * S; i++ )
                data [ i ] -= rhs;
            return ( *this );
        }


        template < typename U >
        const matN < T, S >& operator-= ( const matN < U, S >& rhs ) {
            for ( size_t i = 0; i < S * S; i++ )
                data [ i ] -= rhs.data [ i ];
            return ( *this );
        }


        template < typename U >
        const matN < T, S > operator- ( const U& rhs ) const {
            matN < T, S > out ( *this );
            out -= rhs;
            return out;
        }


        const matN < T, S > operator- ( void ) const {
            auto out = ( *this );
            out      *= -1;
            return out;
        }


        // matrix-matrix product (only for 2 equal size inputs)
        template < typename U >
        matN < T, S > operator*= ( matN < U, S >& m ) {
            matN < T, S > product;
            for ( size_t i = 0; i < S; i++ )
                for ( size_t j = 0; j < S; j++ )
                    for ( size_t k = 0; k < S; k++ )
                        product.data [ S * i + j ] += data [ S * i + k ] * m.data [ S * k + j ];
            std::copy ( product.data.begin(), product.data.end(), data.begin() );
            return ( *this );
        }


        // left *= for scalar
        const matN < T, S >& operator*= ( const T& rhs ) {
            for ( size_t i = 0; i < S * S; i++ )
                data [ i ] *= rhs;
            return ( *this );
        }


        // operator * (matrix pruduct for matrix rhs, element-wise for scalar rhs)
        template < typename U >
        const matN < T, S > operator* ( matN < U, S >& rhs ) const {
            auto out = ( *this );
            out      *= rhs;
            return out;
        }


        const matN < T, S > operator* ( const T& rhs ) const {
            auto out = ( *this );
            out      *= rhs;
            return out;
        }


        // multiplication by vector (if v is a column vector)
        // (there is no *= as the output is not of type matN)
        template < typename U >
        vecN < T, S > operator* ( const vecN < U, S >& v ) const {
            vecN < T, S > out;
            for ( size_t i = 0; i < S; i++ )		// column in m
                for ( size_t j = 0; j < S; j++ )	// column in (*this), row in m
                    out [ i ] += at ( i, j ) * v [ j ];
            return ( out );
        }


        // left /= and / for elements and matrices
        const matN < T, S >& operator/= ( const T& rhs ) {
            for ( size_t i = 0; i < S * S; i++ )
                data [ i ] /= rhs;
            return ( *this );
        }


        template < typename U >
        const matN < T, S >& operator/= ( const matN < U, S >& rhs ) {
            ( *this ) *= rhs.inverse();
            return ( *this );
        }


        template < typename U >
        const matN < T, S > operator/ ( const U& rhs ) const {
            auto out = ( *this );
            out      /= rhs;
            return out;
        }


        // in-place reciprocal (used by external function reciprocal(y) )
        void reciprocal_inplace () {
            std::transform ( data.begin(), data.end(), data.begin(), [] ( T e ) { return 1 / e; } );
        }


        // in-place hadamard (element-wise multiplication)
        void hadamard_inplace ( matN < T, S > const& rhs ) {
            std::transform ( data.begin(), data.end(), rhs.data.begin(), data.begin(), [] ( T e1, T e2 ) { return e1 * e2; } );
        }


        //////////////////////////////////////////////////////////////
        // code that computes the inverse of 2x2, 3x3 and 4x4 matrices
        //////////////////////////////////////////////////////////////
        //
        // external code may be linked for larger sizes

        // cofactors -- required for adjoint (adjugate) matrix
        const T cofactor_ij ( size_t i, size_t j ) const {
            vecN < size_t, S > ii;
            vecN < size_t, S > jj;
            double             fac;

            // fill with elements except i
            for ( size_t k = 0; k < i; k++ )
                ii [ k ] = k;
            for ( size_t k = i; k < 3; k++ )
                ii [ k ] = k + 1;

            // fill with elements except j
            for ( size_t k = 0; k < j; k++ )
                jj [ k ] = k;
            for ( size_t k = j; k < 3; k++ )
                jj [ k ] = k + 1;

            ( fac ) = at ( ii [ 0 ], jj [ 0 ] ) * ( at ( ii [ 1 ], jj [ 1 ] ) * at ( ii [ 2 ], jj [ 2 ] )
                - at ( ii [ 1 ], jj [ 2 ] ) * at ( ii [ 2 ], jj [ 1 ] ) );
            ( fac ) -= at ( ii [ 0 ], jj [ 1 ] ) * ( at ( ii [ 1 ], jj [ 0 ] ) * at ( ii [ 2 ], jj [ 2 ] )
                - at ( ii [ 1 ], jj [ 2 ] ) * at ( ii [ 2 ], jj [ 0 ] ) );
            ( fac ) += at ( ii [ 0 ], jj [ 2 ] ) * ( at ( ii [ 1 ], jj [ 0 ] ) * at ( ii [ 2 ], jj [ 1 ] )
                - at ( ii [ 1 ], jj [ 1 ] ) * at ( ii [ 2 ], jj [ 0 ] ) );

            /* compute sign */
            size_t k = i + j;
            if ( k != ( k / 2 ) * 2 ) {
                ( fac ) = -( fac );
            }

            return T ( fac );
        } // cofactor_ij

        // determinant -- 0 for singular matrices
        T determinant () const {
            switch ( S ) {
                case ( 4 ):
                    return ( cofactor_ij ( 0, 0 ) * at ( 0, 0 ) +
                        cofactor_ij ( 0, 1 ) * at ( 0, 1 ) +
                        cofactor_ij ( 0, 2 ) * at ( 0, 2 ) +
                        cofactor_ij ( 0, 3 ) * at ( 0, 3 ) );
                    break;
                case ( 3 ):
                    return ( data [ 0 ] * ( data [ 4 ] * data [ 8 ] - data [ 5 ] * data [ 7 ] )
                        - data [ 1 ] * ( data [ 3 ] * data [ 8 ] - data [ 5 ] * data [ 6 ] )
                        + data [ 2 ] * ( data [ 3 ] * data [ 7 ] - data [ 4 ] * data [ 6 ] ) );
                    break;
                default:
                    return ( data [ 0 ] * data [ 3 ] - data [ 1 ] * data [ 2 ] );
            } // switch
        } // determinant

        // adjoint (adjugate) matrix -- required for inverse
        matN < T, S > adjoint ( const T scale = 1 ) const {
            matN < T, S > out;
            switch ( S ) {
                case ( 4 ):
                    for ( size_t i = 0; i < S; i++ )
                        for ( size_t j = 0; j < S; j++ )
                            out [ j ] [ i ] = scale * cofactor_ij ( i, j );
                    return out;
                    break;
                case ( 3 ):
                    return matN ( scale * ( data [ 4 ] * data [ 8 ] - data [ 5 ] * data [ 7 ] ),
                                  -scale * ( data [ 1 ] * data [ 8 ] - data [ 2 ] * data [ 7 ] ),
                                  scale * ( data [ 1 ] * data [ 5 ] - data [ 2 ] * data [ 4 ] ),
                                  -scale * ( data [ 3 ] * data [ 8 ] - data [ 6 ] * data [ 5 ] ),
                                  scale * ( data [ 0 ] * data [ 8 ] - data [ 2 ] * data [ 6 ] ),
                                  -scale * ( data [ 0 ] * data [ 5 ] - data [ 2 ] * data [ 3 ] ),
                                  scale * ( data [ 3 ] * data [ 7 ] - data [ 4 ] * data [ 6 ] ),
                                  -scale * ( data [ 0 ] * data [ 7 ] - data [ 1 ] * data [ 6 ] ),
                                  scale * ( data [ 0 ] * data [ 4 ] - data [ 1 ] * data [ 3 ] ) );
                    break;
                default:
                    return matN ( scale * data [ 3 ], -scale * data [ 1 ],
                                  -scale * data [ 2 ], scale * data [ 0 ] );
            } // switch
        }


        // inverse
        const matN < T, S > inverse () const {
            T det = this->determinant();
            if ( det > FLT_EPSILON || det < -FLT_EPSILON )
                return ( this->adjoint ( 1 / det ) );
            else
                return ( *this ) * std::numeric_limits < T >::quiet_NaN();
        }


        /////////////////////////////////////////////////////////////////
        // code that computes eigenvectors of ->only symmetric<- matrices
        /////////////////////////////////////////////////////////////////
        //
        // the Jacobi algorithm applies successive Givens rotations
        // to the largest above-diagonal element, setting them to 0
        // until the matrix is diagonal.


        // for a given row, find index of maximum after the diagonal
        unsigned max_col_upper ( unsigned row ) const {
            unsigned c_max = row + 1;
            for ( unsigned c = row + 2; c < S; c++ )
                if ( std::abs ( at ( row, c ) ) > std::abs ( at ( row, c_max ) ) )
                    c_max = c;
            return c_max;
        }


        // find the maximum entry in the matrix M in O(n) time
        void max_pos_upper ( unsigned&                 i_max,
                             unsigned&                 j_max,
                             vecN < unsigned, S - 1 >& max_idx_row ) const {
            i_max = 0;
            j_max = max_idx_row [ i_max ];
            auto
                max_entry = std::abs ( at ( i_max, j_max ) );
            unsigned
                nm1 = S - 1;

            for ( unsigned i = 1; i < nm1; i++ ) {
                unsigned j = max_idx_row [ i ];
                if ( std::abs ( at ( i, j ) ) > max_entry ) {
                    max_entry = std::abs ( at ( i, j ) );
                    i_max     = i;
                    j_max     = j;
                } // if abs
            } // for i
        } // maxEntry

        // Eigenvectors and -values FOR SYMMETRIC MATRICES ONLY
        // This is Jacobi's algorithm, only uses upper diagonal
        //      It diagonalises the matrix, so that the values on the diagonal
        //		are eigenvalues. The required rotations can also be applied to
        //		an identity matrix, to yield the corresponding eigenvectors.
        //
        // based on https://github.com/jewettaij/jacobi_pd
        ev < T, S > diagonalise_sym ( bool     vectors  = true, 			        // set to false for eigenvalues only
                                      unsigned max_iter = 100000 ) const {	// decrease to escape slow convergence

            matN < T, S >
                m ( *this );							// local copy
            ev < T, S >
                ev;									// output eigenvalues and -vectors
            vecN < unsigned, S - 1 >
                max_idx_row;						// row 0..S-2: column idx of highest value

            if ( vectors )
                ev.m = matN ( 1 );                       // this is a matrix with scalar 1 on the diagonal ( "eye" )

            for ( unsigned i = 0; i < S - 1; i++ )			//Initialize the "max_idx_row[]" array
                max_idx_row [ i ] = m.max_col_upper ( i );	//(which is needed by max_pos_upper())

            for ( unsigned iter = 0; iter <= max_iter; iter++ ) {
                unsigned i, j;
                m.max_pos_upper ( i, j, max_idx_row );	// Find the maximum entry in the matrix. Store in i,j

                // If m[i][j] is small compared to m[i][i] and m[j][j], set it to 0 and update max.
                if ( ( m [ i ] [ i ] + m [ i ] [ j ] == m [ i ] [ i ] ) &&
                    ( m [ j ] [ j ] + m [ i ] [ j ] == m [ j ] [ j ] ) ) {
                    m [ i ] [ j ]     = 0.0;
                    max_idx_row [ i ] = m.max_col_upper ( i );
                }  // if 0

                // if the maximum element is 0
                if ( m [ i ] [ j ] == 0.0 )
                    break;

                // Otherwise, apply a rotation to make M[i][j] = 0
                rotation
                    r = m.CalcRot ( i, j );				// Calculate the parameters of the rotation matrix.
                m.ApplyRot ( r, i, j, max_idx_row ); 	// Apply this rotation to the M matrix.
                if ( vectors )							// Optional: the eigenvectors are requested, then
                    ev.m.ApplyRotLeft ( r, i, j );		// apply the rotation to the eigenvector matrix
            } // for iter

            // copy m's diagonal as the eigenvalues
            for ( size_t r = 0; r < S; r++ )
                ev.v [ r ] = m [ r ] [ r ];

            return ev;
        } // eigen_int

        // calculate the rotation needed to zero the pivot
        // and store the angle's cosine, sine and tangent
        rotation CalcRot ( unsigned i,		    // row index
                           unsigned j ) const {	// column index

            rotation
                r { 1 , 1 , 1 };
            double
                M_jj_ii = at ( j, j ) - at ( i, i );

            if ( M_jj_ii != 0.0 ) {
                r.t = 0.0;
                double
                    kappa = M_jj_ii,
                    M_ij  = at ( i, j );

                if ( M_ij != 0.0 ) {
                    kappa /= ( 2.0 * M_ij );
                    // t satisfies: t^2 + 2*t*kappa - 1 = 0
                    // (choose the root which has the smaller absolute value)
                    r.t = 1.0 / ( std::sqrt ( 1 + kappa * kappa ) + std::abs ( kappa ) );
                    if ( kappa < 0.0 )
                        r.t = -r.t;
                } // if Mij
            } // if  Mjjii

            r.c = 1.0 / std::sqrt ( 1 + r.t * r.t );
            r.s = r.c * r.t;
            return r;
        }


        // apply the Givens rotation Q^T * M * Q
        void ApplyRot ( rotation                  r, // angle
                        unsigned                  i,		// row index
                        unsigned                  j,		// column index
                        vecN < unsigned, S - 1 >& max_idx_row ) {
            // Recall that:
            // c = cos(θ)
            // s = sin(θ)
            // t = tan(θ) (which should be <= 1.0)

            // Compute the diagonal elements of M that have changed:
            at ( i, i ) -= r.t * at ( i, j );
            at ( j, j ) += r.t * at ( i, j );
            // Note: This is algebraically equivalent to:
            // M[i][i] = c*c*M[i][i] + s*s*M[j][j] - 2*s*c*M[i][j]
            // M[j][j] = s*s*M[i][i] + c*c*M[j][j] + 2*s*c*M[i][j]

            //Update the off-diagonal elements of M that will change (above the diagonal)

            //assert(i < j);
            at ( i, j ) = 0.0;

            //compute M[w][i] and M[i][w] for all w!=i,considering above-diagonal elements

            for ( unsigned w = 0; w < i; w++ ) {		// 0 <= w <  i  <  j < n
                at ( i, w ) = at ( w, i );		// backup the previous value. store below diagonal (i>w)
                at ( w, i ) = r.c * at ( w, i ) - r.s * at ( w, j );	//M[w][i], M[w][j] from previous iteration
                if ( i == max_idx_row [ w ] )
                    max_idx_row [ w ] = max_col_upper ( w );
                else if ( std::abs ( at ( w, i ) ) > std::abs ( at ( w, max_idx_row [ w ] ) ) )
                    max_idx_row [ w ] = i;
                //assert(max_idx_row[w] == max_col_upper(M, w));
            } // for w
            for ( unsigned w = i + 1; w < j; w++ ) {		// 0 <= i <  w  <  j < n
                at ( w, i ) = at ( i, w );		// backup the previous value. store below diagonal (w>i)
                at ( i, w ) = r.c * at ( i, w ) - r.s * at ( w, j ); //M[i][w], M[w][j] from previous iteration
            } // for w
            for ( unsigned w = j + 1; w < S; w++ ) {      // 0 <= i < j+1 <= w < n
                at ( w, i ) = at ( i, w ); //backup the previous value. store below diagonal (w>i)
                at ( i, w ) = r.c * at ( i, w ) - r.s * at ( j, w ); //M[i][w], M[j][w] from previous iteration
            } // for w

            // now that we're done modifying row i, we can update max_idx_row[i]
            max_idx_row [ i ] = max_col_upper ( i );

            //compute M[w][j] and M[j][w] for all w!=j,considering above-diagonal elements
            for ( unsigned w = 0; w < i; w++ ) {			// 0 <=  w  <  i <  j < n
                at ( w, j ) = r.s * at ( i, w ) + r.c * at ( w, j ); // M[i][w], M[w][j] from previous iteration
                if ( j == max_idx_row [ w ] )
                    max_idx_row [ w ] = max_col_upper ( w );
                else if ( std::abs ( at ( w, j ) ) > std::abs ( at ( w, max_idx_row [ w ] ) ) )
                    max_idx_row [ w ] = j;
            } // for w
            for ( unsigned w = i + 1; w < j; w++ ) {      // 0 <= i+1 <= w <  j < n
                at ( w, j ) = r.s * at ( w, i ) + r.c * at ( w, j ); //M[w][i], M[w][j] from previous iteration
                if ( j == max_idx_row [ w ] )
                    max_idx_row [ w ] = max_col_upper ( w );
                else if ( std::abs ( at ( w, j ) ) > std::abs ( at ( w, max_idx_row [ w ] ) ) )
                    max_idx_row [ w ] = j;
                //assert(max_idx_row[w] == max_col_upper(M, w));
            } // for w
            for ( unsigned w = j + 1; w < S; w++ ) {      // 0 <=  i  <  j <  w < n
                at ( j, w ) = r.s * at ( w, i ) + r.c * at ( j, w ); //M[w][i], M[j][w] from previous iteration
            }
            // now that we're done modifying row j, we can update max_idx_row[j]
            max_idx_row [ j ] = max_col_upper ( j );
        } //Jacobi::ApplyRot()

        // apply one Givens rotation
        void ApplyRotLeft ( rotation r,	// angle
                            unsigned i,		// row index
                            unsigned j ) {	// column index

            for ( unsigned v = 0; v < S; v++ ) {
                auto
                    Miv     = at ( i, v ); //backup E[i][v]
                at ( i, v ) = r.c * at ( i, v ) - r.s * at ( j, v );
                at ( j, v ) = r.s * Miv + r.c * at ( j, v );
            } // for v
        } // ApplyRotLeft
    }; // class matN

    // non-members of matN for matN
    template < typename U, unsigned S >
    std::ostream& operator<< ( std::ostream& out, const matN < U, S >& m ) {
        auto last = 2 * S - 2;
        out << "( ";
        for ( size_t i = 0; i < S; i++ ) {
            if ( i )
                out << "  ";
            for ( size_t j = 0; j < S; j++ ) {
                out << std::setfill ( ' ' ) << std::setw ( 8 ) << m [ i ] [ j ] << "  ";
                if ( ( i + j ) < last )
                    std::cout << ", ";
            }
            if ( i < ( S - 1 ) )
                out << "\n";
        }
        out << " )"; // use two ANSI backspace characters '\b' to overwrite final ", "
        return out;
    }


    template < typename U, unsigned S >
    std::istream& operator>> ( std::istream& in, matN < U, S >& v ) {
        for ( size_t i = 0; i < S * S; i++ )
            in >> v.data [ i ];
        return in;
    }


    // right +, -, * and / operators
    template < typename T, unsigned S >
    inline matN < T, S > operator+ ( T x, matN < T, S > y ) {
        return y + x;
    }


    template < typename T, unsigned S >
    inline matN < T, S > operator* ( T x, matN < T, S > y ) {
        return y * x;
    }


    template < typename T, unsigned S >
    inline matN < T, S > operator- ( T x, matN < T, S > y ) {
        return -y + x;
    }


    template < typename T, unsigned S >
    inline matN < T, S > operator/ ( T x, matN < T, S > y ) {
        return reciprocal ( y ) * x;
    }


    // matrix-vector product (v is a column vector)
    template < typename T, typename U, unsigned S >
    const vecN < T, S > operator* ( const matN < U, S >& m, const vecN < T, S >& v ) {
        vecN < T, S > out;
        for ( size_t i = 0; i < S; i++ )
            for ( size_t j = 0; j < S; j++ )
                out [ i ] += m [ i ] [ j ] * v [ j ];
        return out;
    }


    // identity matrix I
    template < typename T, unsigned S >
    constexpr matN < T, S > eye ( T v = T ( 1 ) ) {
        return matN < T, S > ( v );
    }


    // reciprocal, return 1/e at every element e's location
    template < typename T, unsigned S >
    matN < T, S > reciprocal ( matN < T, S > m ) {				// reciprocal: 1/x for all elements x
        m.reciprocal_inplace();
        return m;
    }


    // hadamard product (element-wise multiplication)
    template < typename T, typename U, unsigned S >
    const matN < T, S > hadamard ( const matN < U, S >& m, const matN < T, S >& n ) {
        m.hadamard_inplace ( n );
        return m;
    }


    // aliases for 2-, 3- and 4-dimensional vectors
    template < typename T >
    using vec2 = vecN < T, 2 >;

    template < typename T >
    using vec3 = vecN < T, 3 >;

    template < typename T >
    using vec4 = vecN < T, 4 >;

    template < typename T >
    using mat2 = matN < T, 2 >;

    template < typename T >
    using mat3 = matN < T, 3 >;

    template < typename T >
    using mat4 = matN < T, 4 >;


    template < typename T >
    mat4 < T > build_affine_matrix ( const vec3 < T >& col0, const vec3 < T >& col1, const vec3 < T >& col2, const vec3 < T >& col3 ) {
        mat4 < T >
            M;

        // Assuming column-major ordering (adjust if row-major)
        M [ 0 ] [ 0 ] = col0 [ 0 ];
        M [ 0 ] [ 1 ] = col1 [ 0 ];
        M [ 0 ] [ 2 ] = col2 [ 0 ];
        M [ 0 ] [ 3 ] = col3 [ 0 ];
        M [ 1 ] [ 0 ] = col0 [ 1 ];
        M [ 1 ] [ 1 ] = col1 [ 1 ];
        M [ 1 ] [ 2 ] = col2 [ 1 ];
        M [ 1 ] [ 3 ] = col3 [ 1 ];
        M [ 2 ] [ 0 ] = col0 [ 2 ];
        M [ 2 ] [ 1 ] = col1 [ 2 ];
        M [ 2 ] [ 2 ] = col2 [ 2 ];
        M [ 2 ] [ 3 ] = col3 [ 2 ];
        M [ 3 ] [ 0 ] = 0.0f;
        M [ 3 ] [ 1 ] = 0.0f;
        M [ 3 ] [ 2 ] = 0.0f;
        M [ 3 ] [ 3 ] = 1.0f;

        return M;
    }
} // namespace bis

#endif // BISIMAGE_ALG_HPP_INCLUDED
