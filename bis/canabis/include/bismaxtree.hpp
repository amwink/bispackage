#ifndef BISMAXTREE_HPP_INCLUDED
#define BISMAXTREE_HPP_INCLUDED

/** \brief support parallel sorting
 *
 */
#include <execution>

/** \brief bismaxtree is a subclass of bisimage
 */
#include "bisimage.hpp"

/** \brief more goodies from the standard library
 *
 */
#include <map>
#include <type_traits>

/** \brief bis: namespace for multidimensional images
 *
 *  This namespace contains the bisimage class for
 *  creating and processing multidimensional images.
 */
namespace bis {
    /* use an integer type for storing maxtree levels
 */
    typedef int level_t;

    /* This enum is for evaluationg attributes later: strings
 * don't work in a switch statements but strings that
 * are mapped to enums do, see:
 *
 * 	https://www.codeguru.com/cpp/cpp/cpp_mfc/article.php/c4067/Switch-on-Strings-in-C.htm
 *
 */

    enum
        stringvalue {
        evnotdefined,
        evsize,
        evmass,
        evmin,
        evmax,
        evdirect,
        evsubtract,
        evend
    };


    /* This static is for choosing attributes later: strings
 * don't work in a switch statements but strings that are
 * mapped to enums do, see:
 *
 * 	https://www.codeguru.com/cpp/cpp/cpp_mfc/article.php/c4067/Switch-on-Strings-in-C.htm
 *
 */

    static std::map < std::string, stringvalue >
    attributevalues = {
        { "size" , evsize } ,
        { "mass" , evmass }
    };


    /* This static is for choosing a mode for attribute
 * filtering based on a value (scalar / vector):
 *
 *  minimum:  remove components with lower attribute values and all children
 *  maximum:  keep components with high enough values and all their parents
 *  direct:   remove components with lower attribute values, leave children intact
 *  subtract: remove components with lower attribute values, lowering children's levels
 *
 */

    static std::map < std::string, stringvalue >
    modevalues = {
        { "minimum" , evmin } ,
        { "maximum" , evmax } ,
        { "direct" , evdirect } ,
        { "subtract" , evsubtract }
    };


    /* Maxtree class
 *
 * It inherits from bisimage to build a tree directly from its
 * own points and to simplify returning maps etc as images.
 *
 */

    template < typename value_type >
    class bismaxtree: public bisimage < value_type > {
        // self and superclass
        using self       = bismaxtree < value_type >;
        using superclass = bisimage < value_type >;
        using superclass::datavec;
        using superclass::data;


        typedef struct component {
            level_t                                            level;  										// quantised level
            size_t                                             uniq;											// number of points with exactly this level
            size_t                                             size;    										// number of points with at least this level
            size_t                                             root;    										// offset of 1st point
            size_t                                             parent;											// parent component number
            std::vector < size_t >                             children;								// components on top of (*this)
            std::vector < size_t >                             points;								// 1D points (only unique - not children)
            std::map < std::string, std::vector < double_t > > attributes;	// add any number of attributes
        } component;

    protected:
        /** \brief the header, data, sizes and strides should
     *         be usable by subclasses
     *
     * components: vector with the max-tree components, including the points in the tree structure
     *
     */
        std::vector < component >
        components;

        static constexpr size_t
        undefined = std::numeric_limits < size_t >::max();

    public:
        /** \brief default constructor
	 *
	 * (leves members empty)
	 *
	 */
        bismaxtree () {
        }


        /** \brief destructor
	 *
	 * no allocations with new are used, so no
	 * delete required - members go out of scope
	 *
	 */
        ~bismaxtree () {
        }


        /** \brief constructor from a bisimage
	 *
	 * This constructor takes an n-dimensional image
	 * and bulds its maxtree representation
	 */
        bismaxtree ( const bisimage < value_type >& rhs,
                     const level_t                  levels       = UINT16_MAX,
                     const char                     connectivity = 6,
                     const std::string              method       = "Berger" )
            : bisimage < value_type > ( rhs ) {
            ////////////////////////////////////////////////////////////////////////////////
            //
            // offsets in the image for connectivities
            // assuming strides in 2d / 3d images
            //	2D		 4: only horizontal and vertical neighbours
            //			 8: horizontal, vertical and diagonal neighbours
            //	3D		 6: only horizontal, vertical or sideways neighbours
            //			26: all horizontal, vertical sideways and combinations
            //
            auto
                neighbours = superclass::neighbours ( connectivity );

            auto
                mn = *std::min_element ( datavec.begin(), datavec.end() ),
                mx = *std::max_element ( datavec.begin(), datavec.end() );

            ////////////////////////////////////////////////////////////////////////////////
            //
            // quantise the image, store in "quant"
            //

            std::vector < level_t >
                quant ( data.size(), 0 );
            std::vector < size_t >
                cdata ( data.size(), 0 );

            if ( ( std::is_same < value_type, float >::value ) || ( std::is_same < value_type, float >::value ) )
                // proper quantisation for floating point data types -- otherwise too many checks needed
                std::transform ( data.begin(), data.end(), quant.begin(),
                                 [&mn, &mx, &levels] ( auto input ) {
                                     return ( input - mn ) * levels / ( mx - mn );
                                 } );
            else
                // simpler algorithm for integers: first check case if our image fits in "levels" - in which case just copy
                if ( ( mx - mn ) < levels )
                    std::transform ( data.begin(), data.end(), quant.begin(),
                                     [&mn] ( auto input ) {
                                         return ( input - mn );
                                     } );
                else {
                    // if the image contains more unique intensity levels than "levels", divide by the proper scalar
                    auto factor = static_cast < float > ( mx - mn ) / levels;
                    std::transform ( data.begin(), data.end(), quant.begin(),
                                     [&mn, &factor] ( auto input ) {
                                         return ( ( input - mn ) / factor );
                                     } );
                }

            ////////////////////////////////////////////////////////////////////////////////
            //
            // sort sorted intensities in the data vector "sorted"
            // and also keep an array "indices" to see where they were in the image
            //

            std::vector < size_t > indices ( data.size() );

            std::iota ( indices.begin(), indices.end(), 0 );      // fill with 0, 1, 2, ..
            std::stable_sort ( indices.begin(), indices.end(),    // 'data' sorted for determining 'indices'
                               [&] ( size_t i, size_t j ) { return ( quant [ i ] < quant [ j ] ); } );

            // the parent vector
            std::vector < size_t > parent ( quant.size(), undefined );

            ////////////////////////////////////////////////////////////////////////////////
            //
            // build the max-tree from the quantised image
            // using the method from Berger's ICIP 2007 paper
            // http://dx.doi.org/10.1109/ICIP.2007.4379949
            //

            if ( method == "Berger" ) {
                std::vector < size_t > zpar ( quant.size(), undefined );
                std::vector < size_t > root ( quant.size(), 0 );
                std::vector < size_t > rank ( quant.size(), 0 );
                std::vector < bool >   visited ( quant.size(), false );

                // std::string letters = "CDHAFBIGEJ"; // from Berger's 2007 ICIP paper
                for ( size_t i = 0; i < indices.size(); i++ ) {
                    size_t
                        p = indices [ indices.size() - i - 1 ]; // point at index, step from top - bottom

                    parent [ p ]  = p;          // pixel at this (higher level) starts as parent
                    zpar [ p ]    = p;          //							as union-find parent
                    root [ p ]    = p;
                    visited [ p ] = true;

                    auto x = p;          // keep this as zpar

                    // this is valid for Bergers 2007 ICIP example
                    // std::cout << "level " << quant[p] << ", procesing node " << p << " (" << letters[p] << ")" <<
                    // std::endl;

                    for ( unsigned k = 0; k < neighbours.size(); k++ ) {	// k: neighbour offset
                        long long n = p + neighbours [ k ];					// n: storage position of neighbour

                        if ( ( n > -1 ) &&
                            ( ( static_cast < size_t > ( n ) ) < indices.size() ) &&
                            this->valid_neighbours ( n, p, 1 ) ) {
                            if ( visited [ n ] ) {					// if n has been visited it has a zpar

                                // this is valid for Bergers 2007 ICIP example
                                // std::cout << "looking at neighbour " << n << " (" << letters[n] << ")";

                                size_t r = static_cast < size_t > ( n );		// r = root: index of neighbour q
                                while ( r != zpar [ r ] ) 						//     whose zpar points to itself
                                    r = zpar [ r ];							//     (short version of 'findroot')

                                if ( r != x ) {
                                    parent [ root [ r ] ] = p;

                                    if ( rank [ x ] < rank [ r ] ) {
                                        zpar [ x ] = r;
                                        root [ r ] = p;
                                        x          = r;
                                    } else {
                                        zpar [ r ] = p;

                                        if ( rank [ r ] >= rank [ p ] )
                                            rank [ p ] += 1;
                                    }

                                    // this is valid for Bergers 2007 ICIP example
                                    // std::cout << " whose new root is now " << p << " (" << letters[p] << ")";
                                } // if r and p need joining

                                // std::cout << std::endl;
                            } // if n has a root r
                        } // if neighbour n in image
                    } // for n neighbours n of p
                } // for p

                ////////////////////////////////////////////////////////////////////////////////
                //
                // link leaves to roots
                //

                for ( auto p: indices ) {
                    auto q = parent [ p ];
                    if ( quant [ parent [ q ] ] == quant [ q ] )
                        parent [ p ] = parent [ q ];
                } // for pi

                ////////////////////////////////////////////////////////////////////////////////
                //
                // identify components ( ≥1 per level ) at each point
                //
                level_t
                    ccount              = 0;
                cdata [ indices [ 0 ] ] = 0;
                for ( auto p: indices ) {
                    if ( quant [ parent [ p ] ] == quant [ p ] )
                        cdata [ p ] = cdata [ parent [ p ] ];
                    else
                        cdata [ p ] = ++ccount;
                } // for pi

                ////////////////////////////////////////////////////////////////////////////////
                //
                // store components: { number, intensity, size, pos. root, number parent }
                // --> at this point, 'size' is *only* the number of points with this label
                //
                components.resize ( ccount + 1 );
                for ( size_t p = 0; p < cdata.size(); p++ ) {
                    auto c = cdata [ p ];
                    if ( ! components [ c ].size ) {
                        components [ c ].root   = p;
                        components [ c ].level  = quant [ p ];
                        components [ c ].parent = cdata [ parent [ root [ p ] ] ];
                    }
                    components [ c ].size++;
                    components [ c ].points.push_back ( p );
                }

                ////////////////////////////////////////////////////////////////////////////////
                //
                // add higher components to lower: size = uniq + all childrens' sizes
                //
                for ( size_t c = 0; c < components.size(); c++ )       // just copy 'size' to 'uniq'
                    components [ c ].uniq = components [ c ].size;
                for ( size_t c = components.size() - 1; c > 0; c-- ) { // add 'uniq's of children to size
                    components [ components [ c ].parent ].size += components [ c ].size;
                    components [ components [ c ].parent ].children.push_back ( c );
                }
                for ( size_t c = 0; c < components.size(); c++ )       // sort children from ow to high label
                    std::reverse ( components [ c ].children.begin(), components [ c ].children.end() );
            } // if Berger method used
        } // constructor from image

        /** \brief (deep) copy constructor
	 *
	 * copies from an existing bismaxtree
	 */
        bismaxtree ( const bismaxtree& rhs ) {
        }


        /** \brief assignment operator
	 *
	 * assigns contents of the right-hand side (RHS) maxtree to (*this)
	 */
        const bismaxtree < value_type >& operator= ( bismaxtree < value_type >& rhs ) {
        } // assignment

        /** \brief get a component's points
	 *
	 * get the list of points in a component <comp_start> and include up to <comp_end>
	 */
        const std::vector < size_t > getpoints ( size_t comp_start, size_t comp_end = 0,
                                                 bool   sorted                      = false, std::vector < level_t > *mylevels = nullptr ) {
            std::vector < size_t >
                mypoints;
            auto
                chigh = ( ! comp_end ) ? components.size() : comp_end;
            bool
                use_levels = ( mylevels != nullptr ) ? true : false,
                root_level = false;

            mypoints.insert ( mypoints.end(), components [ comp_start ].points.begin(), components [ comp_start ].points.end() );

            // if an array of levels is used, initialise and fill it
            if ( use_levels ) {
                if ( ! mylevels->size() )
                    root_level = true;
                mylevels->insert ( mylevels->end(), mypoints.size(), components [ comp_start ].level );
            }

            for ( auto c: components [ comp_start ].children )
                if ( c <= chigh ) {
                    auto vec = getpoints ( c, chigh, sorted, mylevels );
                    mypoints.insert ( mypoints.end(), vec.begin(), vec.end() );
                }

            // if the points are sorted and levels are used, these need to be sorted too
            if ( sorted && root_level ) {
                if ( ! use_levels )

                    std::sort ( mypoints.begin(), mypoints.end() );

                else {
                    std::vector < size_t > indices ( mypoints.size() );
                    std::iota ( indices.begin(), indices.end(), 0 );
                    std::stable_sort ( indices.begin(), indices.end(),
                                       [&] ( size_t i, size_t j ) { return ( mypoints [ i ] < mypoints [ j ] ); } );

                    for ( size_t i = 0; i < mypoints.size(); i++ )

                        while ( indices [ i ] != i ) {
                            // indices of the current / target position
                            size_t indi = indices [ i ];
                            size_t ind  = indices [ indi ];

                            // values at the target position
                            size_t  pnt = mypoints [ indi ];
                            level_t lev = ( *mylevels ) [ indi ];

                            // copy current indices and values to target positions
                            indices [ indi ]       = indi;
                            mypoints [ indi ]      = mypoints [ i ];
                            ( *mylevels ) [ indi ] = ( *mylevels ) [ i ];

                            // copy target indices and values to current positions
                            indices [ i ]       = ind;
                            mypoints [ i ]      = pnt;
                            ( *mylevels ) [ i ] = lev;
                        } // while
                } // if use_levels
            } // if sorted

            return ( mypoints );
        } // getpoints

        /** \brief return a bisimage with the intensities of selected components
	 *
	 * sets only the points in the image that belong to certain components
	 *
	 */
        bisimage < value_type > setpoints ( size_t comp_start, size_t comp_end = 0,
                                            bool   sort                        = true, bool use_levels = true ) {
            std::vector < level_t >
                found ( superclass::data.size(), 0 );
            std::vector < level_t >
                mylevels;
            std::vector < level_t >
                *levptr = ( use_levels ) ? &mylevels : nullptr;
            bisimage < value_type >
                output = ( *this );
            std::vector < size_t >
                mypoints = getpoints ( comp_start, comp_end, sort, levptr );

            size_t counter = 0;
            for ( auto p: mypoints )
                found [ p ] = ( use_levels ) ? mylevels [ counter++ ] : 1;
            output.vector_set ( found );

            return ( output );
        } // setpoints

        /** \brief add components' attribute to their list
	 *
	 * Inserts an attribute in each component's attribute list
	 * 	- similarly to getpoints() -- higher components pass down their points -- but:
	 * 	- return vector is emptied for component 0 (if called for entire tree)
	 *  - accumulated points are used for attibute computation
	 *
	 */
        const std::vector < size_t > addattr ( std::string attribute,
                                               size_t      comp_start = 0,
                                               size_t      comp_end   = 0 ) {
            std::vector < size_t >
                mypoints;
            auto
                cend = ( ! comp_end ) ? components.size() : comp_end;

            // first gather all the points belonging to the component
            for ( auto c: components [ comp_start ].children )
                if ( c <= cend ) {
                    auto vec = addattr ( attribute, c );
                    mypoints.insert ( mypoints.end(), vec.begin(), vec.end() );
                }

            // then compute attribute (vector of double_t) based on points
            switch ( attributevalues [ attribute ] ) {
                case evsize: // give each component its size attribute ( # points )
                    components [ comp_start ].attributes [ "size" ] = { static_cast < double > ( components [ comp_start ].size ) };
                    break;
                case evmass: // give the sum of all image values at the locations in mypoints
                    components [ comp_start ].attributes [ "mass" ] = {
                        std::accumulate ( mypoints.begin(), mypoints.end(), 0.,
                                          [ & ] ( double_t a, size_t b ) { return a + data [ b ]; } )
                    };
                    break;
                default:
                    std::cout << "Unknown attribute: " << attribute << std::endl;
            }

            if ( ! comp_start )	// just to tidy up really, the points were for communicating between parents / children
                mypoints.resize ( 0 );

            return ( mypoints );
        } // getpoints

        /* Remove a node from the component tree by
	 *   -- copying its points to its parent
	 *   -- linking its children to its parent
	 */
        void removeself ( size_t component_index ) {
            auto cc = components [ component_index ],
                 pc = components [ cc.parent ];

            pc.points.insert ( pc.points.end(), cc.points.begin(), cc.points.end() );	// copy own points to parent
            cc.points.clear();															// clear own points

            cc.size = 0;																// thus, (uniqe) size = 0
            cc.uniq = 0;

            for ( auto c: cc.children ) {												// move every child to parent
                components [ c ].parent = cc.parent;
                pc.children.insert ( c );
            }
            cc.children.clear();														// clear own children
            pc.children.erase ( std::remove ( pc.children.begin(),
                                              pc.children.end(),
                                              component_index ), 						// remove from parent's children list
                                pc.children.end() );									// https://en.wikipedia.org/wiki/Erase%E2%80%93remove_idiom

            cc.attributes.clear();														// clear own attributes
            cc.wasremoved = true;														// set self to removed

            return;
        }


        /* Filter the tree baased on attrbute "name" having a {value}
	 */
        void filter ( const std::string&              attrname,
                      const std::vector < double_t >& attrval_lo,
                      const std::string&              mode       = "subtract",
                      size_t                          comp_start = 0,
                      size_t                          comp_end   = 0,
                      const std::vector < double_t >& attrval_hi = {},
                      bool                            wasremoved = false ) {
            for ( auto c: components ) // first check if all components have this attribute
                if ( c.attributes.find ( attrname ) == c.attributes.end() ) {
                    std::cerr << "Warning: not all components have attribute [" << attrname << "], nothing filtered." << std::endl;
                    return;
                } // for c

            // check if our attribute uses only 1 number (often enough as many are scalars)
            bool scalar_attr = ( attrval_lo.size() == 1 ) ? true : false; // is this true in this case?

            if ( scalar_attr ) {								// makes it much easier

                // get the current component's attribute value and parent
                double cvalue = components [ comp_start ].attributes [ attrname ] [ 0 ];

                double_t fbvalue = attrval_lo [ 0 ]; 			// get the first value - lower threshold
                double_t ftvalue = cvalue + 1;
                if ( attrval_hi.size() )
                    ftvalue = attrval_hi [ 0 ];			// get the first value - upper threshold

                switch ( modevalues [ mode ] ) {
                    case evmin: // delete all chidren of deleted components

                    { // if you should be / parent was removed -> remove and then tell children to

                        auto p = components [ comp_start ].parent;
                        if ( ( cvalue < fbvalue ) || ( cvalue > ftvalue ) || wasremoved ) {
                            removeself ( comp_start );
                            for ( auto c: components [ comp_start ].children )
                                filter ( attrname, attrval_lo, mode, c, comp_end, { attrval_hi }, true );
                        } // if cvalue
                    } // scope
                    break;

                    case evmax: // keep components if at least 1 child is kept

                    { // first check children, only try to delete if none remain (search kids first)

                        bool cremove = true;
                        for ( auto c: components [ comp_start ].children ) {
                            filter ( attrname, attrval_lo, mode, c, comp_end, attrval_hi, false );
                            if ( ! components [ c ].wasremoved ) {
                                cremove = false;
                                break;
                            } // if wasremoved
                        } // for c

                        // only delete if all children are deleted and attribute outside range
                        if ( cremove && ( ( cvalue < fbvalue ) || ( cvalue > ftvalue ) ) )
                            removeself ( comp_start );
                    } // scope
                    break;

                    case evdirect: // delete component and lower own level, but keep children's levels

                        // deletion test is only base on attribute
                        if ( ( cvalue < fbvalue ) || ( cvalue > ftvalue ) )
                            removeself ( comp_start );

                        // after that, filter children
                        for ( auto c: components [ comp_start ].children )
                            filter ( attrname, attrval_lo, mode, c, comp_end, attrval_hi, false );

                        break;

                    case evsubtract: // delete component, lower own and children's level

                        // if filter is called with 'subtract' and wasremove == true  -> lower level by 1
                        //                                         wasremove == false -> check attribute
                        if ( wasremoved )
                            components [ comp_start ].level--;
                        else if ( ( cvalue < fbvalue ) || ( cvalue > ftvalue ) ) {
                            removeself ( comp_start );
                            for ( auto c: components [ comp_start ].children )
                                filter ( attrname, attrval_lo, mode, c, comp_end, attrval_hi, true );
                        }

                        // after that, filter children
                        for ( auto c: components [ comp_start ].children )
                            filter ( attrname, attrval_lo, mode, c, comp_end, attrval_hi, false );

                        break;

                    default:
                        std::cout << "Unknown mode: " << mode << std::endl;
                } // switch mapstringvalues
            } // if scalar_attr

            return;
        } // filter

        /*
	* make std::cout so that it summarises the tree
	*
	*/
        friend std::ostream& operator<< ( std::ostream& sout, const bismaxtree& output ) {
            for ( size_t c = 0; c < output.components.size(); c++ ) {
                sout << " component " << std::setfill ( ' ' ) << std::setw ( 3 ) << c
                    << ": { size: " << std::setfill ( ' ' ) << std::setw ( 3 ) << output.components [ c ].size
                    << ", (unique: " << std::setfill ( ' ' ) << std::setw ( 3 ) << output.components [ c ].uniq
                    << "), root: " << std::setfill ( ' ' ) << std::setw ( 3 ) << output.components [ c ].root
                    << ", level: " << std::setfill ( ' ' ) << std::setw ( 3 ) << output.components [ c ].level
                    << ", parent: " << std::setfill ( ' ' ) << std::setw ( 3 ) << output.components [ c ].parent
                    << ", children: " << std::setfill ( ' ' ) << std::setw ( 3 ) << output.components [ c ].children << " }"
                    << std::endl;
                // sout	<< "points: " << output.components [ c ].points << std::endl;
            }

            return ( sout );
        } // friend std::ostream

        /*
	* augment the maxtree by adding an attribute to every component
	*
	*/
    }; // class bismaxtree
} // namespace bis

#endif // BISNIFTIIMAGE_HPP_INCLUDED


/*

Here’s a high-level outline of how we can decompose your current code into smaller, clearer member functions — each one
corresponding to a logical phase of Berger’s algorithm. We’ll keep the overall structure close to your working version,
but adopt modern C++ conventions and xtensor data structures.

class MaxTree {
public:
	using index_t  = size_t;
	using level_t  = uint16_t;
	using value_t  = float;

	struct Component {
		index_t parent;
		level_t level;
		std::vector<index_t> pixels;
		std::unordered_map<std::string, double> attributes;
	};

	MaxTree(const xt::xarray<value_t>& image, size_t levels);

	void quantise_image();
	void sort_indices();
	void build_tree_berger();
	void assign_components();
	void compute_attributes();

	// Helper utilities
	inline index_t offset(const xt::xindex& idx) const;
	std::vector<xt::xindex> neighbours(const xt::xindex& idx) const;

	std::vector<Component> components;

private:
	xt::xarray<value_t>  image_;
	xt::xarray<level_t>  qimage_;
	std::vector<index_t> sorted_indices_;
	xt::xarray<index_t>  parent_, zpar_, rank_;
	xt::xarray<bool>     visited_;

	std::array<size_t,3> shape_;
	size_t nvox_;
	size_t nlevels_;
};

That’s the skeleton. Now the methods.

1. Quantisation
void MaxTree::quantise_image() {
	auto mn = xt::amin(image_)();
	auto mx = xt::amax(image_)();

	qimage_ = xt::cast<level_t>(
		(image_ - mn) * (nlevels_ - 1) / (mx - mn)
	);
}

This is completely vectorized, no loops.

2. Sort indices by quantized intensity (descending)
void MaxTree::sort_indices() {
	auto flat = xt::ravel(qimage_);
	sorted_indices_.resize(flat.size());
	std::iota(sorted_indices_.begin(), sorted_indices_.end(), 0);

	std::sort(sorted_indices_.begin(), sorted_indices_.end(),
			  [&](index_t a, index_t b) {
				  return flat[a] > flat[b];  // descending
			  });
}

3. Build the max-tree (Berger-style flood)
void MaxTree::build_tree_berger() {
	parent_  = xt::full<index_t>({nvox_}, nvox_);  // nvox_ = undefined
	zpar_    = xt::full<index_t>({nvox_}, nvox_);
	rank_    = xt::zeros<index_t>({nvox_});
	visited_ = xt::zeros<bool>({nvox_});

	for (auto p : sorted_indices_) {
		visited_[p] = true;
		zpar_[p] = p;

		// Explore neighbours
		for (auto n : neighbours(xt::unravel_index(p, shape_))) {
			auto q = offset(n);
			if (!visited_[q]) continue;

			// Classic union-find with rank heuristic
			auto zp = find_root(p);
			auto zq = find_root(q);
			if (zp == zq) continue;

			if (rank_[zp] < rank_[zq]) std::swap(zp, zq);
			zpar_[zq] = zp;
			if (rank_[zp] == rank_[zq]) rank_[zp] += 1;

			parent_[zq] = zp;  // tree parent relation
		}
	}
}
(find_root() can be a private inline function implementing path compression on zpar_.)

4. Assign components
void MaxTree::assign_components() {
	components.clear();
	components.resize(nvox_);

	for (index_t i = 0; i < nvox_; ++i) {
		index_t root = find_root(i);
		auto& c = components[root];
		c.level = qimage_[i];
		c.pixels.push_back(i);
	}
}

At this point, components may still contain many “empty” entries for unused root indices — we can prune them:
components.erase(
	std::remove_if(components.begin(), components.end(),
				   [](const Component& c){ return c.pixels.empty(); }),
	components.end()
);

5. Compute attributes
Once components exist, you can compute any statistics:
void MaxTree::compute_attributes() {
	for (auto& c : components) {
		c.attributes["mass"] = static_cast<double>(c.pixels.size());

		double mean_val = 0.0;
		for (auto p : c.pixels)
			mean_val += image_[p];
		c.attributes["mean_intensity"] = mean_val / c.pixels.size();
	}
}
If you ever switch to xtensor components, you could replace that last loop with:
auto vals = xt::view(image_, xt::adapt(c.pixels));
c.attributes["mean_intensity"] = xt::mean(vals)();

find_root() — classic disjoint-set “find with path compression”
This is standard in Berger’s algorithm and many morphological hierarchies.

in the example I wrote them as if they were standard helpers, because conceptually they’re so natural to have that way.
Let’s fill in exactly how they look — first find_root() (for the union–find structure), then neighbours()
(for 3D image adjacency).

inline MaxTree::index_t MaxTree::find_root(index_t p)
{
	// Path compression
	if (zpar_[p] != p)
		zpar_[p] = find_root(zpar_[p]);
	return zpar_[p];
}

This assumes zpar_ is your “parent in the disjoint set” array (not necessarily the same as the final tree parent_, though they coincide at the end).
The inline here makes it effectively inlined everywhere (important for performance).

If you want to make it iterative (to avoid recursion in huge trees):

inline MaxTree::index_t MaxTree::find_root(index_t p)
{
	index_t root = p;
	while (zpar_[root] != root)
		root = zpar_[root];
	// Path compression
	while (zpar_[p] != root) {
		index_t next = zpar_[p];
		zpar_[p] = root;
		p = next;
	}
	return root;
}

neighbours() — generating 3D voxel adjacency (6-, 18-, or 26-connected)
Here’s a simple 6-connected version (faces only).
We use xt::xindex (a small fixed-size vector of indices, e.g. {x, y, z}).

std::vector<xt::xindex> MaxTree::neighbours(const xt::xindex& idx) const
{
	std::vector<xt::xindex> result;
	result.reserve(6);

	const std::array<int, 3> dx = {1, -1, 0};
	const std::array<int, 3> dy = {0, 1, -1};
	const std::array<int, 3> dz = {0, 0, 1};

	const size_t x = idx[0], y = idx[1], z = idx[2];

	if (x > 0)           result.push_back({x - 1, y, z});
	if (x + 1 < shape_[0]) result.push_back({x + 1, y, z});
	if (y > 0)           result.push_back({x, y - 1, z});
	if (y + 1 < shape_[1]) result.push_back({x, y + 1, z});
	if (z > 0)           result.push_back({x, y, z - 1});
	if (z + 1 < shape_[2]) result.push_back({x, y, z + 1});

	return result;
}

If you prefer 26-connected (faces + edges + corners), just nest over displacements:

std::vector<xt::xindex> MaxTree::neighbours(const xt::xindex& idx) const
{
	std::vector<xt::xindex> result;
	result.reserve(26);
	for (int dz = -1; dz <= 1; ++dz)
	for (int dy = -1; dy <= 1; ++dy)
	for (int dx = -1; dx <= 1; ++dx) {
		if (dx == 0 && dy == 0 && dz == 0)
			continue;
		auto x = static_cast<int>(idx[0]) + dx;
		auto y = static_cast<int>(idx[1]) + dy;
		auto z = static_cast<int>(idx[2]) + dz;
		if (x >= 0 && x < static_cast<int>(shape_[0]) &&
			y >= 0 && y < static_cast<int>(shape_[1]) &&
			z >= 0 && z < static_cast<int>(shape_[2]))
			result.push_back({static_cast<size_t>(x),
							  static_cast<size_t>(y),
							  static_cast<size_t>(z)});
	}
	return result;
}

offset() — convert {x, y, z} to 1D offset (row-major layout)

This is the piece that ties the indexing together.

inline MaxTree::index_t MaxTree::offset(const xt::xindex& idx) const
{
	return idx[0] * shape_[1] * shape_[2]
		 + idx[1] * shape_[2]
		 + idx[2];
}

If you ever switch to xtensor’s own flattening helpers, you could just use:

auto flat_index = xt::ravel_index(idx, shape_);

…but for performance and clarity, the manual offset is perfectly fine.

inline xt::xindex MaxTree::unravel_index(index_t p) const
{
	xt::xindex idx(3);
	idx[2] = p % shape_[2];
	p /= shape_[2];
	idx[1] = p % shape_[1];
	idx[0] = p / shape_[1];
	return idx;
}



*/
