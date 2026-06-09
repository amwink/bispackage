
#ifndef BISIMAGE_HPP_INCLUDED
#define BISIMAGE_HPP_INCLUDED


/** \brief Cimg.h: header-only C++ library for handling pictures
 *
 * Downloaded from https://framagit.org/dtschump/CImg/raw/master/CImg.h
 * it can save images as BMP picturs without requiring extra libraries
 */
#include "CImg.h"


/**
 * @brief bisimage_mats.hpp: matrix and vector sizes often used in images
 *        handmade 3D/4D vectors and matrices
 */
#include "bisimage_mats.hpp"


/**
 * @brief linear algebra with images
 * @param the_str
 */
# include "bisimage_maths.hpp"


/** \brief bisimage_types.hpp: basic input types, enumerations and exceptions
 *
 * Including Gaussian filters/noise and 3D/4D vectors
 */
#include "bisimage_types.hpp"


/** \brief Also using the full benefit of standard library functionality
 *
 */
#include <queue>
#include <random>
//#include <limits>
#include <numeric>
//#include <iomanip>
#include <fstream>
#include <iostream>
//#include <type_traits>
#include <initializer_list>


/** \brief	remove whitespace from the start and end of a string -- does not need to be in the bis namespace
 */
inline std::string trim ( std::string the_str ) {
    the_str.erase ( the_str.find_last_not_of ( "\t\n\v\f\r " ) + 1 );
    the_str.erase ( 0, the_str.find_first_not_of ( "\t\n\v\f\r " ) );

    return the_str;
}


/** \brief readablefile -- returns true or thows exception
 *
 * the filename is and old-fashioned character array
 *
 */
inline bool readablefile ( const char *filename ) {
    std::ifstream file;
    try {
        file.open ( filename );
        file.get();
        file.close();
    }
    catch ( std::ifstream::failure& e ) {
        std::cerr << "Exception (" << e.what() << ")opening/reading/closing file " << filename << "\n";
        return false;
    }

    return true;
} // readablefile


/** \brief	parse a (simple) format-string by replacing ecape sequences by non-printing characters
 * 			https://stackoverflow.com/questions/27617903/how-to-parse-a-string-with-raw-escape-sequences
 */
inline std::string parse ( const std::string& s ) {
    std::stringstream ss { "" };

    for ( size_t i = 0; i < s.length(); i++ ) {
        if ( s.at ( i ) == '\\' ) {
            switch ( s.at ( i + 1 ) ) {
                case 'n':
                    ss << '\n';
                    i++;
                    break;
                case 't':
                    ss << '\t';
                    i++;
                    break;
                case 'r':
                    ss << '\r';
                    i++;
                    break;
                case '"':
                    ss << '\"';
                    i++;
                    break;
                default:
                    ss << '\\';
                    break;
            }
        } else {
            ss << s.at ( i );
        }
    }

    return ss.str();
}


/** \brief bis: namespace for multidimensional images
 *
 *  This namespace contains the bisimage class for
 *  creating and processing multidimensional images.
 */
namespace bis {
    /** Functions outside of the bisimage class.
 *  These can be used by bisimage objects,
 *  but are not required by the class and do
 *  not require it themselves.
 *
 */
    bool readablefile ( const char *filename );


    /** \brief pixelImport -- memory buffer to typename
 *
 *  template parameters:
 *  BufElem:    the element type of the input buffer (e.g., float)
 *  Data:       the target container (e.g., a vector<double>)
 *
 *  function parameters:
 *  pixelbuffer:    pointer to the start of the input buffer
 *  bufsize:        length of the input buffer (in elements)
 *  data:           pointer to the start of the target container's buffer
 *
 */
    template < typename BufElem, typename Data >

    void pixelImport ( void *pixelbuffer, size_t bufsize, Data *databuf ) {
        typedef typename Data::value_type value_type;

        BufElem *
            buffer = ( BufElem* ) pixelbuffer;
        Data
            & dataref = *databuf;

        for ( unsigned i = 0; i < bufsize; i++ )
            dataref [ i ] = ( value_type ) ( buffer [ i ] );
    };


    /** \brief class template bisimage for n-dimensional images
 * uses xtensor adaptor to represent and access N-dimensional "data" data
 *
 * voxel type T can be any scalar type (char, short, int, float, double)
 */
    template < typename value_type >
    class bisimage {
    public:
        /* \brief self-referring type definitions and aliases
	 *
	 * See	https://xtensor.readthedocs.io/en/latest/adaptor.html#adapting-std-vector for how to adapt a vector to multidimensional access
	 * But we need to know the type instead of using "auto", see
	 * 		https://coliru.stacked-crooked.com/a/69dcbe647febc4e2
	 *
	 */
        using self         = bisimage < value_type >;
        using buffer_type  = std::vector < value_type >;
        using shape_type   = std::vector < std::size_t >;
        using strides_type = std::vector < std::ptrdiff_t >;

        // Force column-major layout
        using data_type = xt::xarray_adaptor < buffer_type&,
                                               xt::layout_type::column_major,
                                               shape_type,
                                               xt::xtensor_expression_tag >;

    protected:
        /** \brief the header, data, sizes and strides should
     *         be usable by subclasses bisnifti and bisdicom
     *
     * datavec: vector with the pixel data
	 * data:    xtensor n-dimensional array
     *
     */
        buffer_type
        datavec = { 0 };
        shape_type
        datashape = { 1 };
        data_type       // the layout is a template parameter, it cannot be changed
        data = xt::adapt < xt::layout_type::column_major > ( datavec, datashape );

        /** \brief getdata() - return a reference to the data vector
     *
     * for giving subclasses access to the 1D storage
     *
     */
        std::vector < value_type >& getdata () {
            return datavec;
        }


    public:
        /** \brief default constructor
         */
        bisimage () {
            // std::cout << "Initial shape: " << data.shape() << std::endl;
            // std::cout << "Initial strides: " << data.strides() << std::endl;
        }

        /** \brief destructor
                  (virtual to work with derived classes)
         */
        virtual ~bisimage () = default;

        /** \brief (deep) copy constructor
     *
     * copies datavec, sizes and header from an existing bisimage
     * (using the assignment operator)
     */
        bisimage ( const bisimage& rhs ): datavec ( rhs.datavec ),
                                          datashape ( rhs.datashape ),
                                          data ( datavec, datashape ) {}


        /** \brief constructor from a shape_type
     *
     * initialises a bisimag with a certain shape
     *
     */
        bisimage ( const std::initializer_list < size_t >& newshape )
            : datavec ( std::accumulate ( newshape.begin(), newshape.end(), 1, std::multiplies < size_t >() ) ), // Resize datavec
              datashape ( newshape ),                                                                           // initialise shape
              data ( datavec, datashape ) {}                                                               // initialise data

        /** \brief assignment operator
     *
     * assigns datavec, sizes and strides of the
     * right-hand side (RHS) image to (*this)
     */
        const bisimage < value_type >& operator= ( const bisimage < value_type >& rhs ) {
            if ( this != &rhs ) {									// don't copy yourself
                if ( datavec.size() != rhs.datavec.size() )
                    data.resize ( rhs.data.shape() );				// resize is more work
                else
                    data.reshape ( rhs.data.shape() );				// reshape only works if #el stays the same
                datashape = data.shape();
                std::copy ( rhs.datavec.begin(), rhs.datavec.end(), datavec.begin() );
            }														// if this != rhs
            return *this;
        } // assignment

        /** \brief shape() function to return data shape
	 *
	 * return the data's shape property
	 *
	 */
        const shape_type& shape () const {
            return datashape;
        };

        /** \brief strides() function to return data strides
	 *
	 * return the data's strides
	 *
	 */
        const strides_type strides () const {
            return data.strides();
        };

        /** \brief resize
     *
     * Resizes data (which takes care of datavec)
     *              and updates datashape
     *
     * If the number of elements changes, data may be LOST
     *
     */
        void reshape ( const shape_type& newshape ) {
            size_t
                wantedsize = std::accumulate ( newshape.begin(), newshape.end(), 1, std::multiplies < size_t >() );
            if ( wantedsize != datavec.size() )
                datavec.resize ( wantedsize );

            datashape = newshape;
            data      = xt::adapt < xt::layout_type::column_major > ( datavec, datashape );
        }


        // Generic template for any container-like type
        template < typename ShapeContainer >
        void reshape ( const ShapeContainer& newshape ) {
            shape_type converted_shape ( newshape.begin(), newshape.end() );
            reshape ( converted_shape );  // Call the primary implementation
        }


        // Keep the initializer_list version for convenience with literals
        void reshape ( const std::initializer_list < size_t >& newshape ) {
            shape_type converted_shape ( newshape.begin(), newshape.end() );
            reshape ( converted_shape );
        }


        /** \brief resize1d -- changes the image dimensions for array/vector import
     *              and updates datashape
     *
     * If the number of elements changes, data may be LOST
     */

        void resize1d ( size_t length ) {
            if ( datavec.size() != length )
                datavec.resize ( length );
            else
                data.reshape ( { length } );
            datashape = data.shape();
        }


        void data_info () const {
            std::cout << "Address of datavec: " << static_cast < void* > ( datavec.data() ) << "\n";
            std::cout << "Address of  data:    " << static_cast < void* > ( data.data() ) << "\n";
            std::cout << "Size of datavec:    " << datavec.size() << "\n";
            std::cout << "Size of  data:       " << data.size() << "\n";
            std::cout << "Data type:           " << typeid ( data ).name() << "\n";
        }


        /** \brief operator() for positional addressing
     *
     * for an existing image In, this operator can
     * be used with multidimensional co-ordinates to
     * indicate position, so In(x,y,z) instead of
     * In.datavec[x + y*sizes[1] + z*sizes[1]*sizes[2]].
     *
     * This operator is for reading only.
     */
        template < class... Args >
        value_type const operator() ( Args... args ) const {
            return data ( args... );
        };


        /** \brief operator() for positional addressing
     *
     * This operator is for modifying the data.
     */
        template < class... Args >
        value_type& operator() ( Args... args ) {
            return data ( args... );
        }


        /** \brief operator[] for positional addressing
     *
     * for an existing image In, this operator can
     * be used with multidimensional co-ordinates to
     * indicate position, so im[{x,y,z}] instead of
     * im.datavec [x + y * sizes [ 1 ] + z * sizes [ 1 ] * sizes [ 2 ] ] .
     *
     * Here (square brackets) the offset is computed
     * manually, to support more-dimensional indices
     * (e.g. data(0,2) in round brackets is also
     * data[{0,2,0,0,0}] in square brackets)
     *
     * This operator is for reading only.
     */
        value_type const operator[] ( std::initializer_list < size_t > const& indices ) const {
            auto
                my_strides      = strides();
            size_t const offset =
                std::inner_product ( indices.begin(), indices.end(),
                                     my_strides.begin(),
                                     0 );
            return datavec [ offset ];
        }


        /** \brief operator[] for positional addressing
     *
     * This operator is for modifying the data.
     */
        value_type& operator[] ( std::initializer_list < size_t > const& indices ) {
            auto
                my_strides      = strides();
            size_t const offset =
                std::inner_product ( indices.begin(), indices.end(),
                                     my_strides.begin(),
                                     0 );
            return datavec [ offset ];
        }


        // The same functionality as above, inside the class (as a function)
        const value_type operator[] ( size_t index ) const {
            return datavec [ index ];
        }


        value_type& operator[] ( size_t index ) {
            return datavec [ index ];
        }


        /** \brief vector_set() - sets the data vector but keeps the data dimensions
     *
	 * The input vector should be the same size as the data vector
	 *
     */
        template < typename T >
        void vector_set ( std::vector < T > newdata ) {
            if ( newdata.size() == data.size() )
                std::copy ( newdata.begin(), newdata.end(), data.begin() );
            else

                std::cout << "vector assignment impossible: incommensurate shape";
        }


        /** \brief import from a vector
     *
     * copies datavec, sizes and header from an existing vector
     */
        void import_vector ( const std::vector < value_type >& rhs ) {
            std::cout << "Address of datavec: " << static_cast < void* > ( datavec.data() ) << "\n";
            std::cout << "Address of data: " << static_cast < void* > ( data.data() ) << "\n";

            if ( rhs.size() != datavec.size() ) {
                std::cerr << "WARNING: data re-sized to a 1D array of size " << rhs.size() << "\n";
                resize1d ( rhs.size() );

                // Reinitialize the xtensor adaptor to maintain the link
                data = data_type ( datavec, datashape );
            }

            std::copy ( rhs.begin(), rhs.end(), datavec.begin() );

            std::cout << "Address of datavec: " << static_cast < void* > ( datavec.data() ) << "\n";
            std::cout << "Address of data: " << static_cast < void* > ( data.data() ) << "\n";
        }


        /** \brief import from an initialiser list
     *
     * copies datavec, sizes and header from an existing initialiser list
     */
        void import_initializer_list ( std::initializer_list < value_type > rhs ) {
            if ( rhs.size() != datavec.size() ) {
                std::cerr << "WARNING: data re-sized to a 1D array of size " << rhs.size() << "\n";
                resize1d ( rhs.size() );
            }
            std::copy ( rhs.begin(), rhs.end(), datavec.begin() );
        }


        /** \brief import from an old-fashioned C-style array
     *
     * copies datavec, sizes and header from an existing array
     */
        template < size_t rhs_size >
        void import_array ( const value_type ( &rhs ) [ rhs_size ] ) {
            if ( rhs_size != datavec.size() ) {
                std::cerr << "WARNING: data re-sized to a 1D array of size " << rhs.size() << "\n";
                resize1d ( rhs.size() );
            }
            std::copy ( rhs.begin(), rhs.end(), datavec.begin() );
        }


        /** \brief import from an xtensor
     *
     * copies datavec, sizes and header from an existing array
     */
        template < xt::layout_type L >
        void import_xarray ( const xt::xarray < value_type, L >& rhs ) {
            xt::xarray < value_type, xt::layout_type::column_major > col_major_data ( rhs );
            this->reshape ( col_major_data.shape() );
            std::copy ( col_major_data.storage().begin(),
                        col_major_data.storage().end(),
                        datavec.begin() );
        }


        /** \brief export_xarray() - export to an xt::xarray
     *
     * This is the xtensor data type with dynamic size and shape
     * These dynamic properties make it the most flexible, but slowest, xt container
     *
     * Preserves column-major layout from the internal data adaptor
     */
        xt::xarray < value_type, xt::layout_type::column_major > export_xarray () const {
            return xt::xarray < value_type, xt::layout_type::column_major > ( data );
        }


        /** \brief export_vector() - export to an std:vector
     *
     * This exports the values to a 1D container
     * Because shape information is lost, this is only mainly useful for testing purposes
     *
     */
        std::vector < value_type > export_vector () {
            std::vector < value_type > out ( datavec );
            return out;
        }


        /** \brief neighbour function, returns vector of neighbour offsets
	 *
	 * input: connectivity: integer
	 * 			2D images/3D slices:	4	-> neighbours left, right, before, after
     *									8 	-> neighbours of 4, and 4  diagonals
	 * 			3D images				6	-> neighbours left, right, before, after, below, above
	 * 									26	-> neighbours of 6, and 20 diagonals
     */
        std::vector < long long > neighbours ( unsigned connectivity = 4 ) {
            std::vector < long long >
                nvec;

            auto
                sizes = this->shape();
            auto
                strides = this->strides();

            switch ( connectivity ) {
                default:
                case 4:
                    assert ( sizes.size() >= 2 );
                    nvec = { -strides [ 1 ] , -1 , 1 , strides [ 1 ] };
                    break;
                case 8:
                    assert ( sizes.size() >= 2 );
                    nvec = {
                        -strides [ 1 ] - 1 , -strides [ 1 ] , -strides [ 1 ] + 1 ,
                        -1 , 1 ,
                        strides [ 1 ] - 1 , strides [ 1 ] , strides [ 1 ] + 1
                    };
                    break;
                case 6:
                    assert ( sizes.size() >= 3 );
                    nvec = { -strides [ 2 ] , -strides [ 1 ] , -1 , 1 , strides [ 1 ] , strides [ 2 ] };
                    break;
                case 26:
                    assert ( sizes.size() >= 3 );
                    nvec = {
                        -strides [ 2 ] - strides [ 1 ] - 1 , -strides [ 2 ] - strides [ 1 ] , -strides [ 2 ] - strides [ 1 ] + 1 ,
                        -strides [ 2 ] - 1 , -strides [ 2 ] , -strides [ 2 ] + 1 ,
                        -strides [ 2 ] + strides [ 1 ] - 1 , -strides [ 2 ] + strides [ 1 ] , -strides [ 2 ] + strides [ 1 ] + 1 ,
                        -strides [ 1 ] - 1 , -strides [ 1 ] , -strides [ 1 ] + 1 ,
                        -1 , 1 ,
                        strides [ 1 ] - 1 , strides [ 1 ] , strides [ 1 ] + 1 ,
                        strides [ 2 ] - strides [ 1 ] - 1 , strides [ 2 ] - strides [ 1 ] , strides [ 2 ] - strides [ 1 ] + 1 ,
                        strides [ 2 ] - 1 , strides [ 2 ] , strides [ 2 ] + 1 ,
                        strides [ 2 ] + strides [ 1 ] - 1 , strides [ 2 ] + strides [ 1 ] , strides [ 2 ] + strides [ 1 ] + 1
                    };
                    break;
            } // switch connectivity

            return ( nvec );
        }


        /** brief compute if two neighbours are valid
     *
     * inverse of positional addressing - given a position
     * in the 1D data vector, what are its multidimensional
     * indices?
     */
        inline bool valid_neighbours ( long offset1, long offset2, long delta = 1 ) {
            long
                off1 = offset1,
                off2 = offset2,
                pos1, pos2,
                pd = 0;
            bool
                valid = true;
            auto
                sizes = this->shape();
            auto
                strides = this->strides();


            for ( long d = sizes.size() - 1; d >= 0; d-- ) {
                pos1 = off1 / strides [ d ];
                pos2 = off2 / strides [ d ];
                off1 -= pos1 * strides [ d ];

                if ( ( ( pos1 - pos2 ) > delta ) ||
                    ( ( pos1 - pos2 ) < -delta ) ) {
                    valid = false;
                    break;
                } else {
                    off2 -= pos2 * strides [ d ];

                    if ( pos1 != pos2 )
                        pd++;

                    if ( pd > delta ) {
                        valid = false;
                        break;
                    }
                } // if pos
            } // for d

            return ( valid );
        }


        /** \brief getline3d() returns a 3D line (along a dimension) from a volume
 *
 * Result is a std::vector of value_type
 *
 * The line is sampled along dimension dim ( 0, 1 or 2 respectively)
 * at position pos1, pos2 in the other dimensions
 * ( 1 and 2, 0 and 2, or 0 and 1, respectively).
 */
        const std::vector < value_type > getline3d ( size_t dim = 2, size_t pos1 = 0, size_t pos2 = 0 ) {
            auto
                dimensions = data.shape();
            auto
                strides = data.strides();
            std::vector < value_type >
                out;

            if ( dimensions.size() != 3 ) {
                std::cout << "3D lines must be selected from a 3D image\n";
            } else {
                out.resize ( dimensions [ dim ] );

                switch ( dim ) {
                    default:
                    case 0:
                        out = xt::view ( data, xt::all(), pos1, pos2 );
                        break;
                    case 1:
                        out = xt::view ( data, pos1, xt::all(), pos2 );
                        break;
                    case 2:
                        out = xt::view ( data, pos1, pos2, xt::all() );
                }
            } // if sizes

            return out;
        } // get3Dline

        /** \brief setline3d() puts a 3D line (along a dimension) in a volume
 *
 * Input is a std::vector of value_type
 *
 * The line is inserted along dimension dim ( 0, 1 or 2 respectively)
 * at position pos1, pos2 in the other dimensions
 * ( 1 and 2, 0 and 2, or 0 and 1, respectively).
 */
        void setline3d ( std::vector < value_type >& in,
                         size_t                      dim, size_t pos1, size_t pos2 ) {
            auto
                dimensions = data.shape();
            auto
                strides = data.strides();

            if ( dimensions.size() != 3 ) {
                std::cout << "lines must be selected from a volume\n";
            } else {
                if ( dimensions [ dim ] == in.size() )

                    switch ( dim ) {
                    default:
                        case 0:
                            xt::view ( data, xt::all(), pos1, pos2 ) = in;
                            break;
                        case 1:
                            xt::view ( data, pos1, xt::all(), pos2 ) = in;
                            break;
                        case 2:
                            xt::view ( data, pos1, pos2, xt::all() ) = in;
                    }
                else {
                    std::cerr << "setline: line does not match volume dimension\n";
                }
            } // if sizes

            return;
        } // set3Dline

        /** \brief getslice() returns a 2D slice from a volume
 *
 * Result is an bisimage of value_type
 * which is a copy of slice no. <sli>
 * along dimension <dim> (0, 1, or 2)
 * and at position <sli>.
 */
        bisimage < value_type > *getslice ( size_t dim, size_t sli, std::string filename = "" ) {
            // get a slice from a volume
            // optional: write it out as a .bmp file
            //

            bisimage < value_type > *
                out = nullptr;
            shape_type
                dimensions = data.shape();

            if ( ( dimensions.size() == 3 ) && ( dim < dimensions.size() ) && ( sli < dimensions [ dim ] ) ) {
                out = new bisimage < value_type >;

                switch ( dim ) { 	// expected use: xy slice on z position

                    case 0: {		// yz slice on x position
                        out->reshape ( { dimensions [ 1 ] , dimensions [ 2 ] } );
                        auto
                            inview  = xt::view ( data, sli, xt::all(), xt::all() ),
                            outview = xt::view ( out, xt::all(), xt::all() );
                        outview     = inview;
                    }
                    break;

                    case 1: {		// xz slice on y position
                        out->reshape ( { dimensions [ 0 ] , dimensions [ 2 ] } );
                        auto
                            inview  = xt::view ( data, xt::all(), sli, xt::all() ),
                            outview = xt::view ( out, xt::all(), xt::all() );
                        outview     = inview;
                    }
                    break;
                    default:		// xy slice on y position
                        out->reshape ( { dimensions [ 0 ] , dimensions [ 1 ] } );
                        auto
                            inview  = xt::view ( data, xt::all(), xt::all(), sli ),
                            outview = xt::view ( out, xt::all(), xt::all() );
                        outview     = inview;
                } // switch {

                if ( ! filename.empty() ) {
                    auto
                        canvassize = out->data.shape();
                    cimg_library::CImg < value_type > *
                        my_bitmap = new cimg_library::CImg < value_type > ( out->data.data(),
                                                                            canvassize [ 0 ],
                                                                            canvassize [ 1 ],
                                                                            1, 1, true ); // see https://cimg.eu/reference/structcimg__library_1_1CImg.html
                    my_bitmap->rotate ( 180 );
                    my_bitmap->save_bmp ( filename.c_str() );
                    delete ( my_bitmap );
                } // if filename
            } else {
                std::cout << "slices can only be selected from a 3D image,\nfrom one of the three dimensions\nfrom one of the slice locations";
            } // if dimensions

            return out;
        } // getSlice

        /** \brief setSlice() insert a 2D slice into a volume
 *
 * Slice no. <sli> along
 * dimension <dim> (0, 1, or 2)
 * of the current object is copied from the input
 */
        void setslice ( const bisimage < value_type >& in, size_t dim, size_t sli ) {
            shape_type
                dimensions   = data.shape(),
                indimensions = in.shape();

            if ( ( dimensions.size() == 3 ) && ( dim < dimensions.size() ) && ( sli < dimensions [ dim ] ) ) {
                switch ( dim ) { 	// expected use: xy slice on z position

                    case 0: 		// yz slice on x position
                        if ( ( dimensions [ 1 ] == indimensions [ 1 ] ) && ( dimensions [ 2 ] == indimensions [ 2 ] ) ) {
                            auto
                                ownview = xt::view ( data, sli, xt::all(), xt::all() ),
                                inview  = xt::view ( in, xt::all(), xt::all() );
                            ownview     = inview;
                        } else {
                            std::cerr << "slice cannot be inserted here: wrong sizes\n";
                        }
                        break;

                    case 1:			// xz slice on y position
                        if ( ( dimensions [ 0 ] == indimensions [ 0 ] ) && ( dimensions [ 2 ] == indimensions [ 2 ] ) ) {
                            auto
                                ownview = xt::view ( data, xt::all(), sli, xt::all() ),
                                inview  = xt::view ( in, xt::all(), xt::all() );
                            ownview     = inview;
                        } else {
                            std::cerr << "slice cannot be inserted here: wrong sizes\n";
                        }
                        break;

                    default:
                        if ( ( dimensions [ 0 ] == indimensions [ 0 ] ) && ( dimensions [ 1 ] == indimensions [ 1 ] ) ) {
                            auto
                                ownview = xt::view ( data, xt::all(), xt::all(), sli ),
                                inview  = xt::view ( in, xt::all(), xt::all() );
                            ownview     = inview;
                        } else {
                            std::cerr << "slice cannot be inserted here: wrong sizes\n";
                        }
                } // switch {
            } else {
                std::cout << "slices can only be inserted to a 3D image,\nin one of the three dimensions\nat one of the slice locations";
            } // if dimensions
        } // setslice

        /** \brief getsubvolume() returns a 3D subvolume from a 3D image
 *
 * Ranges are given as xmin, xmax, ymin, ymax, zmin, zmax
 * Input and output are both of type bisimage, and this
 * routine works exclusively with 3D data
 */
        const bisimage < value_type > *getsubvolume ( size_t startx, size_t endx,
                                                      size_t starty, size_t endy,
                                                      size_t startz, size_t endz ) {
            bisimage < value_type > *
                out;
            auto
                dimensions = data.shape();

            if ( dimensions.size() != 3 ) {
                std::cout << "subvolumes can only be selected from a volume\n";
            } else {
                size_t x0 = std::max < size_t > ( startx, 0 ),
                       y0 = std::max < size_t > ( starty, 0 ),
                       z0 = std::max < size_t > ( startz, 0 ),
                       x1 = std::min < size_t > ( endx, dimensions [ 0 ] ),
                       y1 = std::min < size_t > ( endy, dimensions [ 1 ] ),
                       z1 = std::min < size_t > ( endz, dimensions [ 2 ] );

                shape_type
                    out_sizes ( { x1 - x0 , y1 - y0 , z1 - z0 } );

                out->data.resize ( out_sizes );

                auto
                    inview  = xt::view ( data, xt::range ( x0, x1 ), xt::range ( y0, y1 ), xt::range ( z0, z1 ) ),
                    outview = xt::view ( out, xt::all(), xt::all(), xt::all() );

                outview = inview;
            } // if sizes

            return out;
        } // getsubvolume

        /** \brief setsubvolume() inserts a 3D subvolume into a 3D image
 *
 * Ranges are given as xmin, ymin, zmin for where to insert
 * Source and destination are both of type bisimage, and this
 * routine works exclusively with 3D data
 */
        void setsubvolume ( bisimage < value_type >& in,
                            size_t                   startx,
                            size_t                   starty,
                            size_t                   startz ) {
            auto
                dimensions   = data.shape(),
                indimensions = in.data.shape();

            if ( ( dimensions.size() != 3 ) | ( indimensions.size() != 3 ) ) {
                std::cout << "only 3D can be put in only 3D images\n";
            } else {
                size_t x0 = std::max < size_t > ( startx, 0 ),
                       y0 = std::max < size_t > ( starty, 0 ),
                       z0 = std::max < size_t > ( startz, 0 ),
                       x1 = std::min < size_t > ( startx + indimensions [ 0 ], dimensions [ 0 ] ),
                       y1 = std::min < size_t > ( starty + indimensions [ 1 ], dimensions [ 1 ] ),
                       z1 = std::min < size_t > ( startz + indimensions [ 2 ], dimensions [ 2 ] );

                value_type *dptr = &in.data [ 0 ];

                for ( size_t z = z0; z < z1; z++ )
                    for ( size_t y = y0; y < y1; y++ )
                        for ( size_t x = x0; x < x1; x++ )
                            operator[] ( { x , y , z } ) = *dptr++;
            } // if sizes
        } // getsubvolume

        /** \brief filter() filter along dimension {0, 1 or 2} in a 3D image
 *
 * The filter is given as a numrical std::vector
 * this method uses the function filterline
 * (outside this class)
 */
        void filter ( std::vector < double > filt, size_t dim = 2 ) {
            shape_type
                dimensions = data.shape();

            if ( dimensions.size() != 3 ) {
                std::cout << "currently filter works only for 3D images\n";
            } else {
                size_t slicex = ( dim > 0 ) ? 0 : 1;
                size_t slicey = ( dim > 1 ) ? 1 : 2;

                for ( size_t posx = 0; posx < dimensions [ slicex ]; posx++ )

                    for ( size_t posy = 0; posy < dimensions [ slicey ]; posy++ ) {
                        std::vector < value_type >
                            sigl = getline3d ( dim, posx, posy );
                        filterline ( sigl, filt );
                        setline3d ( sigl, dim, posx, posy );
                    } // for posy
            } // if sizes
        } //filter


        /** \brief fwt_slice() apply the fwt to the 2 dimensions of each slice
 *
 * Slice direction is taken as the 1st dimension (this is not standard!).
 * Dimensions 0 and 1 in each slice are dimension 1 and 2 of the input.
 * This methos uses fwtline (outside this class), wavelet basis is given
 * by its name ("Daubecchies4", "Haar").
 */
        void fwt_slices ( std::string wname, size_t level ) {
            // get filter as a vector not a name
            std::vector < double > wvec = owfilter ( wname );

            // set sizes
            auto
                dimensions = data.shape();
            size_t
                xmax = dimensions [ 0 ],
                ymax = dimensions [ 1 ],
                zmax = dimensions [ 2 ];

            // loop over levels
            for ( size_t l = 0; l < level; l++ ) {
                // loop over x slices, do fwt in z then y
                for ( size_t x = 0; x < xmax; x++ ) {
                    for ( size_t y = 0; y < ymax; y++ ) {
                        std::vector < value_type >
                            dwt1 = getline3d ( 2, x, y, 0, zmax );
                        fwtline ( dwt1, wvec, 1 );
                        setline3d ( dwt1, 2, x, y, 0, zmax );
                    } // for y

                    for ( size_t z = 0; z < zmax; z++ ) {
                        std::vector < value_type >
                            dwt1 = getline3d ( 1, x, z, 0, ymax );
                        fwtline ( dwt1, wvec, 1 );
                        setline3d ( dwt1, 1, x, z, 0, ymax );
                    } // for y
                } // for x

                ymax /= 2;
                zmax /= 2;
            } // for l
        } // fwtslices


        /** \brief ifwt_slice() apply the fwt to the 2 dimensions of each slice
 *
 * Slice direction is taken as the 1st dimension (this is not standard!).
 * Dimensions 0 and 1 in each slice are dimension 1 and 2 of the input.
 * This methos uses ifwtline (outside this class), wavelet basis is given
 * by its name ("Daubecchies4", "Haar").
 */
        void ifwt_slices ( std::string wname, size_t level ) {
            // get filter as a vector not a name
            std::vector < double > wvec = owfilter ( wname );

            // set sizes
            auto
                dimensions = data.shape();
            size_t
                xmax = dimensions [ 0 ],
                ymax = dimensions [ 1 ],
                zmax = dimensions [ 2 ];

            // loop over levels
            for ( size_t l = 0; l < level; l++ ) {
                // loop over x slices, do fwt in z then y
                for ( size_t x = 0; x < xmax; x++ ) {
                    for ( size_t y = 0; y < ymax; y++ ) {
                        std::vector < value_type >
                            dwt1 = getline3d ( 2, x, y, 0, zmax );
                        ifwtline ( dwt1, wvec, 1 );
                        setline3d ( dwt1, 2, x, y, 0, zmax );
                    } // for y

                    for ( size_t z = 0; z < zmax; z++ ) {
                        std::vector < value_type >
                            dwt1 = getline3d ( 1, x, z, 0, ymax );
                        ifwtline ( dwt1, wvec, 1 );
                        setline3d ( dwt1, 1, x, z, 0, ymax );
                    } // for y
                } // for x

                ymax *= 2;
                zmax *= 2;
            } // for l
        } // ifwtslices


        /** \brief waveletVisuThresh() apply hard VisuThresh shrinkage
 *         to 2D wavelet channels of each sllice in a 3D image
 *
 * This method is only useful on images after applying
 * the fwt_slices() method, see above, at the same level
 */
        void waveletVisuThresh ( size_t level, value_type booster ) {
            // for 2D wavelet channels in slices, apply the VisuThresh
            // denoising threshold to the detail coefficients. This is
            // defined as sqrt(2 * log(|c|)) wher c is the size of the
            // wavelet channel. These channels are the same size in all
            // slices, so we can select them together.

            auto
                dimensions = data.shape();
            size_t
                xmax = dimensions [ 0 ],
                ymax = dimensions [ 1 ],
                zmax = dimensions [ 2 ];

            for ( size_t l = 0; l < level; l++ ) {
                ymax /= 2;
                zmax /= 2;

                double threshold = booster * sqrt ( 2 * log ( zmax ) / log ( 2 ) );

                {
                    // y only
                    bisimage < value_type >
                        workspace = getsubvolume ( 0, xmax,
                                                   ymax, 2 * ymax,
                                                   0, zmax );
                    for ( size_t i = 0; i < workspace.data.size(); i++ )
                        workspace.data [ i ] *= ( workspace.data [ i ] > threshold );
                    setsubvolume ( workspace, 0, ymax, 0 );
                }

                {
                    // z only
                    bisimage < value_type > workspace = getsubvolume ( 0, xmax,
                                                                       0, ymax,
                                                                       zmax, 2 * zmax );
                    for ( size_t i = 0; i < workspace.data.size(); i++ )
                        workspace.data [ i ] *= ( workspace.data [ i ] > threshold );
                    setsubvolume ( workspace, 0, 0, zmax );
                }

                {
                    // both y and z
                    bisimage < value_type > workspace = getsubvolume ( 0, xmax,
                                                                       ymax, 2 * ymax,
                                                                       zmax, 2 * zmax );
                    for ( size_t i = 0; i < workspace.data.size(); i++ )
                        workspace.data [ i ] *= ( workspace.data [ i ] > threshold );
                    setsubvolume ( workspace, 0, ymax, zmax );
                }
            } // for l
        } // waveletVisuThresh


        int GetNNeigbours ( int ip, int *NeighbourIndices, int ndim, size_t *dimensions ) {
            if ( ndim <= 0 || ndim > 3 ) {
                std::cout << "ERROR: MImage::GetNNeigbours(). ndim (=" << ndim << ") out of range. \n";
                return 0;
            }
            if ( NeighbourIndices == NULL ) {
                std::cout << "ERROR: MImage::GetNNeigbours(). Invalid NULL argument. \n";
                return 0;
            }

            int dimx  = dimensions [ 0 ];
            int dimy  = dimensions [ 1 ];
            int dimz  = dimensions [ 2 ];
            int dimxy = dimx * dimy;

            // Test for out of range
            int ix = ndim > 0 ? ( ip % dimx ) : 0;
            int iy = ndim > 1 ? ( ( ( ip - ix ) / dimx ) % dimy ) : 0;
            int iz = ndim > 2 ? ( ip / dimxy ) : 0;

            if ( ( ndim > 0 && ( ix < 0 || ix >= dimx ) ) ||
                ( ndim > 1 && ( iy < 0 || iy >= dimy ) ) ||
                ( ndim > 2 && ( iz < 0 || iz >= dimz ) ) ) {
                std::cout << "ERROR: MImage::GetNNeigbours(). point index out of range (ix, iy, iz) = (" << ix << ", " << iy << " " << iz << ")\n";
                return 0;
            }

            int NNeig = 0;
            if ( ndim > 0 && dimx > 1 ) {
                if ( ix > 0 )
                    NeighbourIndices [ NNeig++ ] = ip - 1;
                if ( ix < dimx - 1 )
                    NeighbourIndices [ NNeig++ ] = ip + 1;
            }
            if ( ndim > 1 && dimy > 1 ) {
                if ( iy > 0 )
                    NeighbourIndices [ NNeig++ ] = ip - dimx;
                if ( iy < dimy - 1 )
                    NeighbourIndices [ NNeig++ ] = ip + dimx;
            }
            if ( ndim > 2 && dimz > 1 ) {
                if ( iz > 0 )
                    NeighbourIndices [ NNeig++ ] = ip - dimxy;
                if ( iz < dimz - 1 )
                    NeighbourIndices [ NNeig++ ] = ip + dimxy;
            }
            return NNeig;
        }


        bool GetWatershedImage () {
            if ( data.shape().size() != 3 ) {
                std::cout << "ERROR: MImage::GetWatershedImage(). Invalid dimensionality (" << data.shape().size() << "). \n";
                return false;
            }

            value_type max_value = *std::max_element ( data.begin(), data.end() );
            value_type min_value = *std::min_element ( data.begin(), data.end() );
            size_t     ndim      = data.shape().size();
            size_t     NP        = data.size();

            std::vector < int >
                Index ( NP ),
                Dist ( NP ),
                Label ( NP ),
                NeigArr ( 200 ),
                Hist ( max_value + 2 ),
                CHist ( max_value + 2 );

            // check if image needs inverting and do so if yes
            // (if pixel [0] has lower value than maximum/2 ?)
            if ( data [ 0 ] < ( max_value / 2 ) ) {
                std::cout << "inverting ... \n";
                for ( size_t i = 0; i < NP; i++ )
                    data [ i ] = max_value - min_value - data [ i ];
            }

            // build the histogram
            for ( unsigned n = 0; n < NP; n++ )
                Hist [ datavec [ n ] ]++;

            // build the cumulative histogram (differs from histogram after index 0)
            for ( unsigned k = 1; k < max_value + 1; k++ )
                CHist [ k ] = CHist [ k - 1 ] + Hist [ k - 1 ];

            // label point based on value in cumulative histogram -- increasing index to number within intensity
            for ( unsigned n = 0; n < NP; n++ )
                Index [ CHist [ datavec [ n ] ]++ ] = n;

            // subtract histogram from cumulative after labelling
            for ( unsigned k = 0; k < max_value + 1; k++ )
                CHist [ k ] -= Hist [ k ]; // restore cumulative histogram

            CHist [ max_value + 1 ] = NP; // this was still 0

            const int LABELINIT  = -1;
            const int MASK       = -2;
            const int WSHED      = 0;
            const int FICTITIOUS = -3;

            // initialise labels
            for ( unsigned n = 0; n < NP; n++ )
                Label [ n ] = LABELINIT;

            std::queue < int > fifoQueue;
            int                curlab = 0;

            // Geodesic SKIZ of level h-1 inside level h. INCLUDE LAST LEVEL!
            for ( value_type h = min_value; h <= max_value; h++ ) {
                for ( int pixelIndex = CHist [ h ]; pixelIndex < CHist [ h + 1 ]; pixelIndex++ ) { //mask all pixels at level h
                    int ip       = Index [ pixelIndex ];
                    Label [ ip ] = MASK;

                    int NNEig = GetNNeigbours ( ip, NeigArr.data(), ndim, data.shape().data() );

                    for ( int i = 0; i < NNEig; i++ ) {
                        if ( Label [ NeigArr [ i ] ] < 0 && Label [ NeigArr [ i ] ] != WSHED )
                            continue;

                        Dist [ ip ] = 1;  //Initialise queue with neighbours at level h of current basins or watersheds
                        fifoQueue.push ( ip );
                        break;
                    }
                }

                int curdist = 1;
                fifoQueue.push ( FICTITIOUS );

                while ( true ) { // extend basins
                    int voxelIndex = fifoQueue.front();
                    fifoQueue.pop();

                    if ( voxelIndex == FICTITIOUS ) {
                        if ( fifoQueue.empty() )
                            break;

                        fifoQueue.push ( FICTITIOUS );
                        curdist++;
                        voxelIndex = fifoQueue.front();
                        fifoQueue.pop();
                    }

                    int NNEig = GetNNeigbours ( voxelIndex, NeigArr.data(), ndim, data.shape().data() );
                    for ( int i = 0; i < NNEig; i++ ) { // Labelling p by inspecting neighbours
                        if ( Dist [ NeigArr [ i ] ] < curdist && ( Label [ NeigArr [ i ] ] > 0 || Label [ NeigArr [ i ] ] == WSHED ) ) {
                            if ( Label [ NeigArr [ i ] ] > 0 ) { // q belongs to an existing basin or to a watershed
                                if ( Label [ voxelIndex ] == MASK || Label [ voxelIndex ] == WSHED )
                                    Label [ voxelIndex ] = Label [ NeigArr [ i ] ]; // Removed from original algorithm || p.isLabelWSHED() )
                                else if ( Label [ voxelIndex ] != Label [ NeigArr [ i ] ] )
                                    Label [ voxelIndex ] = WSHED;
                            } // end if lab>0
                            else if ( Label [ voxelIndex ] == MASK )
                                Label [ voxelIndex ] = WSHED;
                        } else if ( Label [ NeigArr [ i ] ] == MASK && Dist [ NeigArr [ i ] ] == 0 ) {
                            Dist [ NeigArr [ i ] ] = curdist + 1;   //q is plateau pixel
                            fifoQueue.push ( NeigArr [ i ] );
                        }
                    } // end for, end processing neighbours
                } // end while (loop)

                // Detect and process new minima at level h
                for ( int pixelIndex = CHist [ h ]; pixelIndex < CHist [ h + 1 ]; pixelIndex++ ) { //mask all pixels at level h
                    int ip      = Index [ pixelIndex ];
                    Dist [ ip ] = 0;       // Reset distance to zero

                    if ( Label [ ip ] != MASK )
                        continue;
                    curlab++;       // The pixel is inside a new minimum , create new label
                    fifoQueue.push ( ip );
                    Label [ ip ] = curlab;

                    while ( fifoQueue.size() ) {
                        int voxelIndex = fifoQueue.front();
                        fifoQueue.pop();

                        int NNEig = GetNNeigbours ( voxelIndex, NeigArr.data(), ndim, data.shape().data() );  // replaced ip by voxelIndex
                        for ( int i = 0; i < NNEig; i++ ) { // inspect neighbours of q
                            if ( Label [ NeigArr [ i ] ] != MASK )
                                continue;

                            fifoQueue.push ( NeigArr [ i ] );
                            Label [ NeigArr [ i ] ] = curlab;
                        }
                    } // end while
                } // end for
            } // loop over h

            int MINS = ( 1 << 15 ) - 1;
            for ( unsigned i = 0; i < NP; i++ )
                data [ i ] = short ( std::min ( MINS, Label [ i ] ) );

            return true;
        }


        /*
 * make std::cout so that it prints respecting the dimensions
 * this requires the friend declaration for std::cout
 *
 */
        friend std::ostream& operator<< ( std::ostream& sout, const bisimage output ) {
            sout << output.data;
            return ( sout );
        }


        /** \brief addNormalNoise() add normally distributed noise
 *
 * Uses standard library functions to produce random numbers
 * Parameters mu and sigma are doubles, used in the expected way
 */
        void addNormalNoise ( double mu, double sigma ) {
            // random device class instance, source of 'true' randomness for initializing random seed
            std::random_device randomdevice {};

            // Mersenne twister PRNG, initialized with seed from previous random device instance
            std::mt19937 engine { randomdevice() };

            // set up the distribution
            std::normal_distribution < double > normaldist ( mu, sigma );

            // add noise to the data
            // N (mu, sigma) all with <double> values
            // (non-float leads to unexpected behaviour)
            for ( size_t i = 0; i < data.size(); i++ )
                data [ i ] += normaldist ( engine );
        }


        /** \brief addRicianNoise() add Rician distributed noise
 *
 * Uses standard library functions to produce random numbers
 * Parameters mu and sigma are doubles, used in the expected way
 * for two normal distributions.
 */
        void addRicianNoise ( double mu, double sigma ) {
            // random device class instance, source of 'true' randomness for initializing random seed
            std::random_device randomdevice {};

            // Mersenne twister PRNG, initialized with seed from previous random device instance
            std::mt19937 engine { randomdevice() };

            // set up the distribution
            std::normal_distribution < double > normaldist ( mu, sigma );

            // add Rician noise to the data using 2 normally distributed noise values
            for ( size_t i = 0; i < data.size(); i++ ) {
                double n1  = data [ i ] + normaldist ( engine );
                double n2  = normaldist ( engine );
                data [ i ] = sqrt ( ( n1 * n1 ) + ( n2 * n2 ) );
            }
        }
    }; // class
}; // namespace


#endif // BISIMAGE_HPP_INCLUDED
