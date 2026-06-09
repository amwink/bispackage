#ifndef BISDICOMIMAGE_HPP_INCLUDED
#define BISDICOMIMAGE_HPP_INCLUDED

/** \brief use the standard library for trawling dicom directories
 */
#include <filesystem>
#include <iomanip> // std::setprecision

/** \brief bisdicomimage is a subclass of bisbidsimage
 */
#include "bisbidsimage.hpp"

/** \brief bisdicomimage.hpp uses dcmtk for DICOM file I/O
 *         (basically input), in a single function
 */
#include <set>
#include <oneapi/tbb/detail/_range_common.h>

#include "dcmtk/config/osconfig.h"
#include "dcmtk/dcmdata/dctk.h"
#include "dcmtk/dcmimgle/dcmimage.h"


/** \brief bis: namespace for multidimensional images
 *
 *  This namespace contains the bisimage class for
 *  creating and processing multidimensional images.
 */


namespace bis {

    inline struct {
        bool lefthandnegdet = true; // if true: force lefthand, even if that means flipping Y
    } bisdicom_options;


    /** \brief Forward declarations
     *
     *  These helper functions are interfaces between the DICOM reader class
     *  and lower level libraries such as DCMTK and NIfTI I/O
     *
     *  Their implementations are below the DICOM class member functions
     *
     */


    template < typename DataVec >
    void // load the data from all the slices of a DICOM object, using DCMTK
        getbinarydata ( std::vector < std::string > file_list, unsigned bufsize, DataVec *vec );

    void // parse the CSA 'sub'header in Siemens DICOM files
        parseCSA ( const unsigned char *csabuffer, unsigned long csalength, json& car, std::string jsonfield );

    void // parse the (Phoenix) protocol data in CSA tags from Siemens DICOMs
        parseProtocol ( const char *protbuffer, unsigned long protlength, json& sidecar, std::string csafield, std::string protfield );

    std::string // use DCMTK to get a string container, return it as a std:string
        getItemString ( DcmItem *item, const DcmTagKey& tagKey, const size_t position = 0, const OFBool searchsub = OFFalse );

    std::string // use DCMTK to get a character array, return it as a std:string
        getItemStringArray ( DcmItem *item, const DcmTagKey& tagKey );

    double // use DCMTK to get floating point number, return it as a double
        getItemDouble ( DcmItem *item, const DcmTagKey& tagKey, const size_t position = 0, const OFBool searchsub = OFTrue );

    template < class M, class V > // convert (a sequence of) Siemens mosaics into (a sequence of) image volumes
    void
        unmosaic_into ( const M& mos, V& vol );



    /** \brief Slice Stats
     *
     *  File statistics for each separate DICOM file for
     *  gathering the slices, which may be in different
     *  files or gathered per volume / acquisition
     *
     */
    typedef struct slicestats {
        // make a struct for gathering the slices, which are often in different files:
        std::string filename;   // std::string  filename
        unsigned    innumber;   // unsigned     instance number: should be from 1 to #files
        unsigned    acqnumber;  // unsigned     acquisition number
        float       acqtime;    // float		acquisition time
        float       slipos;     // float		slice position, computed from ImagePositionPatient and ImageOrientationPatient
        float       sliloc;           // float 	    slice location, backup method sometimes (eg Philips DTI) using SliceLocation
        cpart       complex;          // cpart        most images are magnitude, some and / or phase, etc
        float       bval;             // float        strength of the diffusion gradient, in seconds / mm^2
    } slicestats;



    /** \brief DICOM image class
     *
     *  Its main functionality is to import DICOM images and
     *  then convert them to bis objects as soon as possible
     *
     */
    template < typename value_type >

    class bisdicom: public bisbids < value_type > {
        // self (own class) and superclasses
        using self       = bisdicom < value_type >;
        using superclass = bisbids < value_type >;
        using supersuper = bisnifti < value_type >;
        using superhyper = bisimage < value_type >;

    private:
        vec3 < float >         voxsize, slice_orx, slice_ory, slice_norm;
        std::vector < size_t > im_size;
        std::vector < double > slicetimes;

        // necessary forward declarations -- function definitions + implementation are
        // after class definition for general tidiness

        // main functions in the file-reading constructor
        std::vector < slicestats > get_seriesslicedata ( std::string dirname );
        std::vector < std::string > get_intensitydata ( std::vector < slicestats >& series_slicedata );
        void get_metadata ( std::vector < std::string >& series_files );

        // subfunctions of get_seriesslicedata
        void get_series_data ( DcmDataset *dcmdata );
        void add_siemens_series_info ( DcmDataset *dcmdata );
        slicestats get_next_slice ( const std::string& fname, DcmDataset *dcmdata );
        std::vector < slicestats > get_next_mosaic_slices ( const std::string& fname, DcmDataset *dcmdata );
        std::vector < std::string > get_image_types( DcmDataset* dcmdata );
        void add_slope_intercept ( DcmDataset *gsd_data, std::vector<float>& slice_slope, std::vector<float>& slice_intercept );

        // helper functions throughout
        bool is_mosaic ();
        bool is_extended ();

    public:
        bisdicom ( std::string fname, // constructor reads from a dicom file (could be 1 from a series)
                   bool        forceIS = true,
                   // forceIS  == true (default) forces increasing Z indices to correspond to inferior -> superior
                   bool forceRAD = true
                   // forceRAD == true (default) forces increasing X indices to correspond to    right -> left
        ) {
            // get the directory name and base name for later use
            auto basename = std::filesystem::path ( fname ).filename().string(), dirname = std::filesystem::path ( fname ).remove_filename().string();

            // file format used by DCMtk
            DcmFileFormat dcmfile;

            // see
            // https://support.dcmtk.org/redmine/projects/dcmtk/wiki/howto_logprogram
            OFLog::configure ( OFLogger::ERROR_LOG_LEVEL );

            if ( dcmfile.loadFile ( fname.c_str() ).good() ) {
                // load the header into memory
                DcmDataset *const dcmdata = dcmfile.getDataset();

                // for storing DCMTK strings
                OFString tmpstring;

                // if the file is a valid DICOM, get the series UID
                if ( dcmdata->findAndGetOFString ( DCM_SeriesInstanceUID, tmpstring ).good() ) {
                    superclass::sidecar [ "SeriesInstanceUID" ] = std::string ( tmpstring.c_str() );
                    superclass::sidecar [ "filename" ]          = basename.substr ( 0, basename.find_last_of ( '.' ) ) + ".nii.gz";;
                } // if findAndGetOFString

                // if a UID exists, continue by processing all the DICOMs in the series
                // (files with the same UID)
                if ( ! superclass::sidecar [ "SeriesInstanceUID" ].empty() ) {
                    // then scan for DICOMs and get the important stats
                    auto seriesslicedata = get_seriesslicedata ( dirname );

                    // use these stats to read the binary data appropriately
                    auto seriesfiles = get_intensitydata ( seriesslicedata );

                    // add the stats that describe the acquisition
                    get_metadata ( seriesfiles );
                } // series UID not empty
            } // if status.good
        } // constructor that reads from a file

        // We don't want to write DICOM, just BIDS
        void write ( std::string filename = superclass::sidecar [ "filename" ] ) {
            // superclass == bs::bisBIDSimage
            superclass::write ( filename );
        } // write()

    }; // class bisdicom


    /** \brief getSeriesSliceData: 	given a directory name and series instance UID
     *								return the file datawhere all
     *files are found in a std::vector of slicestats (see above)
     *
     */
    template < class value_type >
    std::vector < slicestats >
        bisdicom < value_type >::get_seriesslicedata ( std::string dirname ) {
        OFString                    gsd_string;
        std::vector < std::string > valid_files;
        std::vector < float >       slice_slope, slice_intercept;
        std::vector < slicestats >  seriesslicedata;
        // loop over all files in the directory and add one with matching series UID
        for ( const auto& seriesfile: std::filesystem::directory_iterator ( dirname ) ) {
            DcmFileFormat gsd_file;
            if ( ( gsd_file.loadFile ( seriesfile.path().c_str() ).good() ) && ( gsd_file.getDataset()->findAndGetOFString ( DCM_SeriesInstanceUID, gsd_string ).good() ) && ( gsd_string.c_str() == superclass::sidecar [ "SeriesInstanceUID" ] ) ) valid_files.push_back ( seriesfile.path().string().c_str() );
        } // for seriesfile

        unsigned added_slices   = 0,   // count slices separately from files (e.g. MOSAIC)
                 added_files    = 0;   // count added files, use 1st file for dimensions
        auto          file_iter = valid_files.begin(); // iterator for files in the list with correct UID
        DcmFileFormat gsd_file;            // to open a single DICOM file


        // loop over the list of dicom files with the right series UID
        while ( file_iter != valid_files.end() ) {
            // load the DICOM file using DCMTK
            gsd_file.loadFile ( file_iter->c_str() );

            // get a pointer to the DICOM header data
            auto gsd_data = gsd_file.getDataset();

            // get the crucial series data and start the vector of slice stats
            if ( ! added_files )
                get_series_data ( gsd_data );

            slicestats
                trynextslice = ( get_next_slice ( std::string ( file_iter->c_str() ), gsd_data ) );
            if ( std::isfinite ( trynextslice.slipos ) ) {
                seriesslicedata.push_back( trynextslice);
                if ( !is_mosaic() )
                    added_slices++;
                else
                    added_slices += static_cast<int> ( superclass::sidecar [ "seriesCSA" ] [ "NumberOfImagesInMosaic" ] );
            } // finite slipos

            // check if each slice has its own scale and intercept
            add_slope_intercept ( gsd_data, slice_slope, slice_intercept );

            added_files++;
            file_iter++;

        } // while file_iter

        // put diag to 'true' to print the slice ordering on
        // the screen -- before trying to sort, could be random
        auto
            diag = false;
        if ( diag ) {
            for ( auto slicedata: seriesslicedata )
                std::cout << std::setprecision ( 6 ) << slicedata.filename << "\t" << slicedata.innumber << "\t" << slicedata.acqnumber << "\t" << slicedata.acqtime << "\t" << slicedata.slipos << "\t" << slicedata.sliloc << std::endl;
        } // if diag


        // We know imsize as { Rows, Columns } but we often deal with volumes
        // or even multidimensional time series. Here we infer the number
        // of slices per volume as the number of unique spatial locations.
        // (for now, we take every separate volume as a timepoint)
        if ( is_mosaic() ) {                                            // for mosaic #slices read from MrPhoenixprotocol, #volumes = #files
            im_size.push_back ( static_cast<size_t> ( superclass::sidecar [ "seriesCSA" ] [ "NumberOfImagesInMosaic" ] ) );
            if ( added_files > 1 )
                im_size.push_back ( added_files );
        } else {                                                        // if we don't have a mosaic, what can we make of our set of slices?
            std::set < float >
                unique;                                                 // find all unique slice positions
            for ( auto& s: seriesslicedata )
                unique.insert ( s.slipos );                             // insert if new
            if ( unique.size () > 1 ) {
                im_size.push_back ( unique.size () );                 // if there are more than 1 -> that is dim[2]
                size_t
                    guesst = added_slices / im_size.back();
                if ( ( guesst > 1 ) && ! ( added_slices % guesst ) )    // if #slices multiple of dim[2] -> that multiple is dim[3]
                    im_size.push_back ( guesst );
            } // if unique.size
        }

        // for reading the bnary data in the next part of DICOM conversion, we need to sort the slices
        // according to their volume (in the case of 4D data) and according to their position inside a
        // volume (in the case of at least 3D data).

        // We distinguish 3 types of sorting: extended dicom, mpsaic and classic (2D) dicom.
        // After encountering one, we don't need to do another, so we define is_sorted.
        bool is_sorted = false;

        // Do we have and extended dicom?
        // We don't really support this - leave is_sorted
        if ( (this)->is_extended () )
            std::cout << "Warning: support for extended DICOM is incomplete, sorting as one series.\n";

        // We will try a few different settings, from likely to increasingly far-fetched.
        // Sort by instance number into subsequent volumes.
        std::cout << "sorting by complexpart, image number\n";

        std::sort ( begin ( seriesslicedata ), end ( seriesslicedata ), [] ( auto const&a, auto const&b ) {
            if ( a.complex != b.complex ) return a.complex < b.complex;

            // taken out for now because it sorts the b0 volume whilst scrambling the others
            // if ( a.bval != b.bval )
            //    return a.bval < b.bval;

            return a.innumber < b.innumber;
        } ); // sort by complex + innumber

        is_sorted = ( seriesslicedata [ 0 ].slipos != seriesslicedata [  1 ].slipos );

        // Check if slice 0 and 1 have the same slice position
        // (e.g. Philips fMRI)
        //
        // If yes, sort by acquisition time.
        // Image number remains tie-breaker.

        if ( seriesslicedata.size () > 1 && ! is_sorted ) {
            std::cout << "sorting by complexpart, acquisition time, image number\n";

            std::sort ( begin ( seriesslicedata ), end ( seriesslicedata ),
                        [] ( auto const& a, auto const& b ) {
                            if ( a.complex != b.complex )
                                return a.complex < b.complex;

                            // taken out for now because it sorts the b0 volume whilst scrambling the others
                            // if ( a.bval != b.bval )
                            //    return a.bval < b.bval;

                            if ( a.acqtime != b.acqtime )
                                return a.acqtime < b.acqtime;

                            return a.innumber < b.innumber;
                        } ); // std::sort
        } // if not sorted by complex + instance number

        is_sorted = ( seriesslicedata [ 0 ].slipos != seriesslicedata [  1 ].slipos );

        // Check again if slice 0 and 1 still have the same slice position
        // (e.g. Philips DWI)
        //
        // If yes:
        //
        //   fac             = whether slice positions increase or decrease
        //   lowest_innumber = offset into original sequence
        //   first_slipos    = number of slices in first volume
        //
        // Then sort by
        //
        //   1. complexpart
        //   2. frame within volume (modulo trick)
        //   3. slice position
        //   4. instance number

        if ( seriesslicedata.size () > 1 && !is_sorted ) {

            std::cout << "sorting by complexpart, bval, slice \n";

            auto slipos0 = seriesslicedata [ 0 ].slipos;
            char fac = ( slipos0 < seriesslicedata [ seriesslicedata.size()-1 ].slipos ) ? 1 : -1;

            // for each SP value, rank slices by IN -> that rank is the volume index
            std::map<float, std::vector<int>> sp_to_INs;
            for (auto const& s : seriesslicedata)
                sp_to_INs[s.slipos].push_back(s.innumber);
            for (auto& [sp, ins] : sp_to_INs)
                std::sort(ins.begin(), ins.end());

            auto vol_of = [&](auto const& s) {
                auto const& ins = sp_to_INs[s.slipos];
                return std::lower_bound(ins.begin(), ins.end(), s.innumber) - ins.begin();
            }; // compute volume offset

            std::sort(begin(seriesslicedata), end(seriesslicedata),
                [&](auto const& a, auto const& b) {

                    // 1. phase/magnitude
                    if (a.complex != b.complex)
                        return a.complex < b.complex;

                    // 2. b-value group
                    if (a.bval != b.bval)
                        return a.bval < b.bval;

                    // 3. volume index (SP-rank based, works for all bvals)
                    auto va = vol_of(a);
                    auto vb = vol_of(b);
                    if (va != vb)
                        return va < vb;

                    // 4. spatial position within volume
                    if (a.slipos != b.slipos)
                        return fac * a.slipos < fac * b.slipos;

                    // 5. tiebreak
                    return a.innumber < b.innumber;

                }); // std::sort

        } // if nopt sorted by complex + acq. time + instance numer

        // check if there are more than one slope / intercept values, put them in json
        // later when we build the nifti header, we can only put in the first element
        std::set < float >
            unique;                                                 // find all unique slice positions
        for ( auto const& v: slice_slope )
            unique.insert ( v );
        superclass::sidecar [  "RescaleSlope" ] = unique;

        unique.clear ();
        for ( auto const& v: slice_intercept )
            unique.insert ( v );
        superclass::sidecar [  "RescaleIntercept" ] = unique;

        // check the number of b-values -- if there or more than 1 (non-zero) b-values,
        // assume that we have a diffusion-weighted sequence, store bval and bvec in JSON
        if ( superclass::sidecar [ "Manufacturer"] == "Siemens" ) {
            // look for a shell, i.e. a non-zero b-value in the CSA header
            if ( ( superclass::sidecar.contains ( "seriesCSA" ) ) &&
                ( superclass::sidecar [ "seriesCSA" ].contains ( "Diffusion" ) ) ) {
                std::vector < float>
                    bvalues ( im_size [ 2 ] );
                std::vector < vec3 <float> >
                bvectors ( im_size [ 2 ] );

                superclass::sidecar [ "bval" ] = bvalues;
                superclass::sidecar [ "bvec_dicom" ] = bvectors;
                } // iff diffusion found
            } else {
            unique.clear ();
            for ( auto const& s : seriesslicedata )
                unique.insert ( s.bval );
            if ( unique.size () > 1 ) {
                std::vector < float>
                    bvalues ( im_size [ 2 ] );
                std::vector < vec3 <float> >
                    bvectors;
                size_t
                    gradient_step = is_mosaic() ? 1 : im_size [ 2 ];
                for ( unsigned i = 0; i < seriesslicedata.size(); i += gradient_step ) {
                    gsd_file.loadFile ( seriesslicedata [ i ].filename.c_str() );
                    auto gsd_data = gsd_file.getDataset();
                    bvalues.push_back ( getItemDouble ( gsd_data, DCM_DiffusionBValue ) );
                    if ( ! bvalues.back() )
                        bvectors.emplace_back ( vec3<float> { 0, 0, 0 } );
                    else {
                        vec3 < float >
                            bvec {  static_cast<float> ( getItemDouble ( gsd_data, DCM_DiffusionGradientOrientation, 0 ) ),
                                    static_cast<float> ( getItemDouble ( gsd_data, DCM_DiffusionGradientOrientation, 0 ) ),
                                    static_cast<float> ( getItemDouble ( gsd_data, DCM_DiffusionGradientOrientation, 0 ) )  };
                        bvectors.push_back ( bvec );
                    } // non-zero bval
                } // for each volume
                superclass::sidecar [ "bval" ] = bvalues;
                superclass::sidecar [ "bvec_dicom" ] = bvectors;
            } // if more than 1 bval
        } // no MOSAIC yes diffusion

        // print the slice ordering on the screen -- now after
        // sorting -- one of the schemes should have worked
        diag = true;
        if ( diag ) {
            for ( auto slicedata: seriesslicedata )
                std::cout << std::setprecision ( 6 ) << " ..." << slicedata.filename.substr ( slicedata.filename.size() - 15 ) << "\t" << slicedata.innumber << "\t" << slicedata.acqnumber << "\t" << slicedata.acqtime << "\t" << slicedata.slipos << "\t" << slicedata.sliloc << std::endl;

            std::cout << "writing JSON in get_slicesdata()... ";
            superclass::write_sidecar ( dirname + std::string ( superclass::sidecar [ "filename" ] ) );
            std::cout << "done\n";
        } // if diag

        return ( seriesslicedata );

    } // get_seriesslicedata

    /** \brief get_intensitydata: 	given a std::vector of slicestats (see above)
     * 								process this list to determin the
     * intensity data's dimensions and read them in properly.
     *
     */
    template < class value_type >
    std::vector < std::string > bisdicom < value_type >::get_intensitydata ( std::vector < slicestats >& series_slicedata ) {
        unsigned sli    = 1, // lowest possible #slides
                 vol    = 1; // lowest possible #volumes
        auto num_slices = series_slicedata.size(), // number of slices counted in the listing
             num_files  = num_slices; // number of correct files with correct UID

        // Otherwise: use 'slice location' for sorting slices; if the first two
        // slices have the same 'slice location' but different 'slice position'
        // 										-> use 'slice position'
        // instead
        auto count_by_slipos = false;
        if ( ( series_slicedata [ 0 ].sliloc == series_slicedata [ 1 ].sliloc ) && ( series_slicedata [ 0 ].slipos != series_slicedata [ 1 ].slipos ) ) count_by_slipos = true;

        // Determine slices in one volume. In some cases, such as MOSAIC files,
        // a DICOM file can contain multiple slices. In that case, check the
        // admin for this number.
        if ( is_mosaic() ) {
            sli       = static_cast < unsigned > ( superclass::sidecar [ "seriesCSA" ] [ "NumberOfImagesInMosaic" ] );
            vol       = num_files;
        } else {
            // The #slices per volume (if applicable)is already known as im_size[2],
            // we're checking now that these positions are monotonic in volume 0...
            sli        = 1;
            auto start = ( count_by_slipos ) ? series_slicedata [ 0 ].slipos : series_slicedata [ 0 ].sliloc;
            for ( ; sli < series_slicedata.size(); sli++ ) {
                auto current = ( count_by_slipos ) ? series_slicedata [ sli ].slipos : series_slicedata [ sli ].sliloc;
                if ( current == start ) break;
            } // for sli
            std::cout << "counted slices (before returning to pos 0): " << sli << std::endl;
            vol = sli; // store temporarily in vol, to do a second test with sli

            // ... and we do the same check counting down from the end slice!
            start = ( count_by_slipos ) ? series_slicedata [ num_files - 1 ].slipos : series_slicedata [ num_files - 1 ].sliloc;
            sli   = num_files - 2; // don't test the last slide against itself
            for ( ; sli > 0; sli-- ) {
                auto current = ( count_by_slipos ) ? series_slicedata [ sli ].slipos : series_slicedata [ sli ].sliloc;
                if ( current == start ) {
                    sli++;
                    break;
                } // if current == start
            } // for sli
            sli = num_files - sli; // counting from n-1 down to 0, ya gotta love it

            // check if forwards and backwards are the same
            if ( vol != sli )
                std::cerr << "slices counted in last volume (" << sli << ") not the same as in the first (" << vol << ")\n";
            sli = std::max ( vol, sli );

            // in the case of 2D files, #volumes = #files / (slices per volume)
            vol = num_slices / sli;
            if ( ( superclass::sidecar.contains ( "seriesCSA" ) ) && ( superclass::sidecar [ "seriesCSA" ].contains ( "Volumes" ) ) ) // in the case of a MOSAIC image
                vol = static_cast < unsigned > ( superclass::sidecar [ "seriesCSA" ] [ "Volumes" ] );

            if ( im_size.size() > 3 ) {
                if ( vol != ( num_slices / sli ) ) std::cerr << "number of volumes is not the same as counted from total slices\n";
                else std::cout << "number of volumes checks with number of positions\n";
            } // double-check number of volumes
            superclass::sidecar [ "Volumes" ] = vol;

            std::cout << "counted slices (counting backwards from end): " << sli << std::endl;
        } // if no MOSAIC

        // check if sli and im[2] are the same
        if ( im_size.size() > 2 ) {
            if ( sli != im_size [ 2 ] ) std::cerr << "number of slices in volume is not the same as unique positions\n";
            else std::cout << "number of slices checks with number of positions\n";
        } // double_check slices per volume
        superclass::sidecar [ "Slices" ] = sli;

        // TR of a volume = start time of volume 1 - start time of volume 0
        // (we know sometimes images are acquired in pairs - cater for that)
        if ( vol > 1 )
            superclass::sidecar [ "RepetitionTime" ] = ( ( series_slicedata [ 2 * sli ] ).acqtime - ( series_slicedata [ 0 ] ).acqtime ) / 2.;
        else
            superclass::sidecar [ "RepetitionTime" ] = ( series_slicedata [ sli ] ).acqtime - ( series_slicedata [ 0 ] ).acqtime;

        // re-order slice acquisition sequence
        for ( unsigned i = 0; i < num_files; i++ ) ( series_slicedata [ i ] ).acqnumber = i / int ( superclass::sidecar [ "Slices" ] );

        // sort by acquisition number and if that is the same (multiple
        // vol/timepoint), slice position: sorting by instance number is not working
        // in the case of interleaved stacks
        if ( count_by_slipos )
            std::sort ( begin ( series_slicedata ), end ( series_slicedata ), [] ( auto const& t0, auto const& t1 ) {
                return ( ( ( t0 ).acqnumber < ( t1 ).acqnumber ) || ( ( ( t0 ).acqnumber == ( t1 ).acqnumber ) && ( ( t0 ).slipos < ( t1 ).slipos ) ) );
            } ); // std::sort
        else
            std::sort ( begin ( series_slicedata ), end ( series_slicedata ), [] ( auto const& t0, auto const& t1 ) {
                return ( ( ( t0 ).acqnumber < ( t1 ).acqnumber ) || ( ( ( t0 ).acqnumber == ( t1 ).acqnumber ) && ( ( t0 ).sliloc < ( t1 ).sliloc ) ) );
            } ); // std::sort

        // get a list of only the files, i.e. extract filenames from the structs
        // see https://www.fluentcpp.com/2018/11/09/retrieve-firsts-collection-pairs
        // for how this works for tuples
        std::vector < std::string > seriesfiles;
        std::transform ( begin ( series_slicedata ), end ( series_slicedata ), std::back_inserter ( seriesfiles ), [] ( auto const& fdata ) { return ( fdata ).filename; } );

        std::cout << "writing JSON in get_binarydata()... ";
        superclass::write_sidecar ( "/tmp/test.json" );
        std::cout << "done\n";

        // resize the data array in bisimage for putting the voxels in
        superhyper::reshape ( im_size ); // first 2 always exist, 3 and 4 don't

        // read in the slices -- don't look too close, dirty bit of code...
        if ( ! superclass::sidecar [ "seriesCSA" ].contains ( "MosaicSide" ) ) {
            // no MOSAIC or extended DICOM -> read all the slices
            // read the slices one by one, exact fit of the data (use "this" explicitly
            // to access grandparent class)
            getbinarydata ( seriesfiles, this->getdata().size(), &( this->getdata() ) );
        } else {
            // read the 'mosaics' first, sometimes results in larger data size
            // "slices" really are tiles of N*N slices for every 3D frame
            // where N = ceil ( sqrt ( im_size[2] ) ) stored as "MosaicSide"
            // e.g. 50 slices -> 8x8 mosaic -> 14 extra empties
            unsigned                         mosaic_side  = static_cast < unsigned > ( superclass::sidecar [ "seriesCSA" ] [ "MosaicSide" ] );
            const size_t                     mosaic_width = im_size [ 0 ] * mosaic_side, mosaic_height = im_size [ 1 ] * mosaic_side, vcount = vol;
            typename superhyper::shape_type  mosaic_shape { mosaic_width , mosaic_height , vol };
            typename superhyper::buffer_type mosaic_buffer ( mosaic_width * mosaic_height * vol );
            typename superhyper::data_type   mosaics ( mosaic_buffer, mosaic_shape );
            auto                             mos_view = xt::transpose ( mosaics, { 1 , 0 , 2 } );

            // read the mosaics one by one, exact fit of the data (which is now the size
            // of the "square" mosaic including some dud slices)
            getbinarydata ( seriesfiles, mosaics.size(), &( mosaic_buffer ) );

            // now we need to reorder the slices from mosaic to slice-by-slice
            // this is tricky. Looking at a case where we have a mosaic of 4
            // slices ABCD of 3x3 pixels, we start with:
            //
            // A00 A01 A02  |  B00 B01 B02
            // A10 A11 A12  |  B10 B11 B12
            // A20 A21 A22  |  B20 B21 B22
            // ----------------------------
            // C00 C01 C02  |  D00 D01 D02
            // C10 C11 C12  |  D10 D11 D12
            // C20 C21 C22  |  D20 D21 D22
            //  (this is sequential memory, so A10 follows B02, etc)
            //
            // we want to have them re-ordered as:
            //
            // A00 A01 A02 A10 A11 A12 A20 A21 A22
            // B00 B01 B02 B10 B11 B12 B20 B21 B22
            // C00 C01 C02 C10 C11 C12 C20 C21 C22
            // D00 D01 D02 D10 D11 D12 D20 D21 D22
            //
            // we do this in a routine called unmosaic()

            // our dataset is now size ( mosaicsizeX, mosaicsizeY, volumes )
            // ensure vol is always 4D before unmosaicing
            if ( this->datashape.size() < 4 ) {
                if ( this->datashape.size() < 3 ) this->data.reshape ( { this->datashape [ 0 ] , this->datashape [ 1 ] , 1 } );
                this->data.reshape ( { this->datashape [ 0 ] , this->datashape [ 1 ] , this->datashape [ 2 ] , 1 } );
            } // force 4D

            // mosaic -> volume(s), this assumes 4D
            unmosaic_into ( mos_view, this->data );

            // make previously 2/3D data 2/3D again
            if ( this->datashape.size() < 4 ) {
                this->data.reshape ( { this->datashape [ 0 ] , this->datashape [ 1 ] , this->datashape [ 2 ] } );
                if ( this->datashape.size() < 3 ) this->data.reshape ( { this->datashape [ 0 ] , this->datashape [ 1 ] } );
            } // restore dimensions

        } // if SeriesCSA *does* contain MosaicSide

        // check bisimage size
        std::cout << "data sizes: " << superhyper::data.shape() << std::endl;

        return ( seriesfiles );

    } // get_intensitydata

    /** \brief get_metadata: 	given a std::vector of filenames (see above)
     *							use the values in the headers of
     *these files to complete the JSON sidecar and the NIfTI header.
     */
    template < class value_type >
    void bisdicom < value_type >::get_metadata ( std::vector < std::string >& series_files ) {
        // step 1: input data read from DICOM tags (and/or MOSAIC headers)
        DcmFileFormat dcm0;
        auto          s0 = series_files [ 0 ].c_str();
        dcm0.loadFile ( s0 );
        DcmDataset *ds0 = dcm0.getDataset();

        // read the positions and orientations of slices
        // we had the orientations already, re-read position of slice 0
        // in mosaics this may be the mosaic / slab position not slice
        vec3 < float > pos_1st ( static_cast < float > ( std::stof ( std::string ( getItemString ( ds0, DCM_ImagePositionPatient, 0 ).c_str() ) ) ), static_cast < float > ( std::stof ( std::string ( getItemString ( ds0, DCM_ImagePositionPatient, 1 ).c_str() ) ) ), static_cast < float > ( std::stof ( std::string ( getItemString ( ds0, DCM_ImagePositionPatient, 2 ).c_str() ) ) ) );

        // construct the Rdcm matrix
        // compare with R in dicm2nii at line (about 1703):
        //        R = [R * diag(pixdim) ipp];
        mat4 < float > Rdcm;
        Rdcm.setcol ( slice_orx * voxsize [ 0 ], 0 );
        Rdcm.setcol ( slice_ory * voxsize [ 1 ], 1 );
        Rdcm.setcol ( slice_norm * voxsize [ 2 ], 2 );
        Rdcm.setcol ( pos_1st, 3 );
        Rdcm [ 3 ] [ 3 ] = 1;
        std::cout << "Rdcm :\n" << Rdcm << "\n";

        if ( is_mosaic() ) {
            // for mosaics, the position from the dicom header needs to be adjusted to single-slice
            float          mossidef = std::ceil ( std::sqrt ( im_size [ 2 ] ) ) - 1;
            vec4 < float > moveoffset ( mossidef * this->shape() [ 0 ] / 2, mossidef * this->shape() [ 1 ] / 2, 0, 1 ), newoffset ( Rdcm * moveoffset );
            Rdcm.setcol ( newoffset, 3 );
        } else {
            // for not-mosaics, it is often safer to compute column 2 from the slices' positions
            unsigned sli = im_size [ 2 ] - 1;
            s0           = series_files [ sli ].c_str();
            dcm0.loadFile ( s0 );
            vec3 < float > pos_nth ( static_cast < float > ( std::stof ( std::string ( getItemString ( ds0, DCM_ImagePositionPatient, 0 ).c_str() ) ) ), static_cast < float > ( std::stof ( std::string ( getItemString ( ds0, DCM_ImagePositionPatient, 1 ).c_str() ) ) ), static_cast < float > ( std::stof ( std::string ( getItemString ( ds0, DCM_ImagePositionPatient, 2 ).c_str() ) ) ) ), newcol2 ( ( pos_nth [ 0 ] - pos_1st [ 0 ] ) / sli, ( pos_nth [ 1 ] - pos_1st [ 1 ] ) / sli, ( pos_nth [ 2 ] - pos_1st [ 2 ] ) / sli );
            Rdcm.setcol ( newcol2, 2 );
        } // is_mosaic

        // we want to make the image as 'near-axial' as possible,
        // in the sense that the max of columns {0,1,2} are in rows {0,1,2}.
        // (in other words, maximise the sum of the diagonal elements)
        //
        // ixyz[j] = which row has the largest absolute value in column j
        // see ixyz in https://github.com/xiangruili/dicm2nii/blob/master/dicm2nii.m#L993

        // compute ixyz, the indices of the x (LR), y (AP) and z (IS) dimensions in the image
        vec3 < int > ixyz;
        for ( int j = 0; j < 3; j++ ) {
            int best = 0;
            for ( int i = 0; i < 3; i++ )
                if ( std::abs ( Rdcm [ i ] [ j ] ) > std::abs ( Rdcm [ best ] [ j ] ) ) best = i;
            ixyz [ j ] = best;
        } // for j

        // check if perm is needed
        bool permneeded = false;
        for ( int i = 0; i < 3; i++ )
            if ( ixyz [ i ] != i ) permneeded = true;

        if ( permneeded ) {
            // perm = argsort(ixyz): which column to pull into each position
            // see perm in https://github.com/xiangruili/dicm2nii/blob/master/dicm2nii.m#L1077
            std::array < int, 3 > perm;
            for ( int i = 0; i < 3; i++ ) perm [ ixyz [ i ] ] = i;

            // first the voxel data themselves
            superhyper::data = xt::transpose ( superhyper::data, { perm [ 0 ] , perm [ 1 ] , perm [ 2 ] } );
            // then the dimensions stored in the (grand)parent class
            superhyper::datashape = superhyper::data.shape();
            im_size [ 0 ]         = superhyper::datashape [ 0 ];
            im_size [ 1 ]         = superhyper::datashape [ 1 ];
            im_size [ 2 ]         = superhyper::datashape [ 2 ];
            // then the order of the voxel sizes stored in (*this) object
            voxsize    = vec3 < float > ( voxsize [ perm [ 0 ] ], voxsize [ perm [ 1 ] ], voxsize [ perm [ 2 ] ] );
            slice_norm = vec3 < float > ( slice_norm [ ixyz [ 0 ] ], slice_norm [ ixyz [ 1 ] ], slice_norm [ ixyz [ 2 ] ] );
            // and then the corresponding orientation matrix Rdcm
            mat4 < float > tmpdata ( Rdcm );
            Rdcm.setcol ( getcol ( tmpdata, perm [ 0 ] ), 0 );
            Rdcm.setcol ( getcol ( tmpdata, perm [ 1 ] ), 1 );
            Rdcm.setcol ( getcol ( tmpdata, perm [ 2 ] ), 2 );
        } // if permneeded

        // set the own (nifti type) header - some more DICOM tags needed
        mat4 < float > Rnii = Rdcm;
        std::cout << "Rnii copied:\n" << Rnii << "\n";
        for ( unsigned u = 0; u < 8; u++ ) {
            std::cout << u / 4 << " " << u % 4 << std::endl;
            Rnii [ u / 4 ] [ u % 4 ] *= -1;
        } // for u
        std::cout << "Rnii flipped rows 0-1:\n" << Rnii << "\n";

        // check if dimensions need to be flipped
        // compare this bit of code to the lines after "if pf.reorient" in dicm2nii
        // (column 3 may be "upside down" and column 4 may be the wrong slice position)
        vec3 < int >   flip ( ( Rnii [ 0 ] [ 0 ] < 0 ), ( Rnii [ 1 ] [ 1 ] < 0 ), ( Rnii [ 2 ] [ 2 ] < 0 ) );
        float          detRnii = Rnii.determinant();
        int            detsign = ( detRnii > 0 ) - ( detRnii < 0 );
        mat4 < float > tmpmat  = mat4 < float > ( 1 ); // this is a matrix with scalar 1 on the diagonal - identity

        // if z needs flipping, this cannot be reverted for saving
        // the determinant so we need to take into account already
        // that the determinant will change sign because of the z
        // flipping (negating a single row does that to det(m)).
        if ( flip [ 2 ] ) {
            tmpmat [ 2 ] [ 2 ] = -1;
            tmpmat [ 2 ] [ 3 ] = im_size [ 2 ] - 1;
            detsign            *= -1;
        } // if flip
        if ( ( ( detsign < 0 ) && ( ! bisdicom_options.lefthandnegdet ) ) || // if det < 0 and we don't want that, or
            ( ( detsign > 0 ) && ( bisdicom_options.lefthandnegdet ) ) ) // if it's >0 and we want it to be <0 -> flip
                flip [ 0 ] = ( ! flip [ 0 ] );
        for ( int d = 0; d < 3; d++ )
            if ( flip [ d ] ) {
                tmpmat [ d ] [ d ] = -1;
                tmpmat [ d ] [ 3 ] = im_size [ d ] - 1;
                superhyper::data   = xt::flip ( superhyper::data, d );
            } // if flip
        Rnii = Rnii * tmpmat;
        std::cout << "Rnii after dimension flips:\n" << Rnii << "\n";

        // slice direction should now be positive
        superclass::sidecar [ "Slicedirection" ] = 1;

        // store the orientations in the sidecar
        superclass::sidecar [ "ImageOrientationPatientX" ] = {  slice_orx [ 0 ],  slice_orx [ 1 ],  slice_orx [ 2 ] };
        superclass::sidecar [ "ImageOrientationPatientY" ] = {  slice_ory [ 0 ],  slice_ory [ 1 ],  slice_ory [ 2 ] };
        superclass::sidecar [ "ImageOrientationPatientZ" ] = { slice_norm [ 0 ], slice_norm [ 1 ], slice_norm [ 2 ] };

        // now continue with our Rnii and fill the est of the nifti header
        supersuper::header.reset ( nifti_simple_init_nim() );
        supersuper::header->datatype = getniitype < value_type >();
        nifti_datatype_sizes ( supersuper::header->datatype, &( supersuper::header->nbyper ), &( supersuper::header->swapsize ) );
        auto dicompath = std::filesystem::path ( series_files [ 0 ] );
        nifti_set_filenames ( supersuper::header.get(), dicompath.replace_extension ( "nii.gz" ).string().c_str(), 0, 0 );

        // For MRI the DICOM tag TR, the repetition time, is present, but just to be
        // cautious
        // superclass::sidecar["RepetitionTime"] = ((series_slicedata[2 *
        // sli]).acqtime - (series_slicedata[0]).acqtime) / 2.;
        superclass::sidecar [ "RepetitionTime" ]            = getItemDouble ( ds0, DCM_RepetitionTime );
        auto nvol                                           = static_cast < int > ( std::stof ( getItemStringArray ( ds0, DCM_NumberOfTemporalPositions ) ) );
        superclass::sidecar [ "NumberOfTemporalPositions" ] = ( nvol != number_error ) ? nvol : 1;

        // set dimensions and spacings
        auto my_sizes                    = this->shape();
        supersuper::header->dim [ 0 ]    = my_sizes.size();
        supersuper::header->pixdim [ 0 ] = my_sizes.size();
        if ( supersuper::header->dim [ 0 ] ) {
            supersuper::header->dim [ 1 ]    = my_sizes [ 0 ];
            supersuper::header->pixdim [ 1 ] = voxsize [ 0 ];
            if ( supersuper::header->dim [ 0 ] > 1 ) {
                supersuper::header->dim [ 2 ]    = my_sizes [ 1 ];
                supersuper::header->pixdim [ 2 ] = voxsize [ 1 ];
                if ( supersuper::header->dim [ 0 ] > 2 ) {
                    supersuper::header->dim [ 3 ]    = my_sizes [ 2 ];
                    supersuper::header->pixdim [ 3 ] = voxsize [ 2 ];
                    if ( supersuper::header->dim [ 0 ] > 3 ) {
                        supersuper::header->dim [ 4 ]    = my_sizes [ 3 ];
                        supersuper::header->pixdim [ 4 ] = float ( superclass::sidecar [ "RepetitionTime" ] );
                        // never encountered 5D but you can go on of course
                    } // if >3
                } // if >2
            } // if >1
        } // if >0

        // get rescale slope and intercept - first try DCM_RescaleSlope/Intercept
        //        and if that does not work try DCM_RealWorldValueSlope/Intercept
        supersuper::header->scl_slope = 1;
        supersuper::header->scl_inter = 0;
        if ( ( superclass::sidecar.contains ( "RescaleSlope" ) ) && superclass::sidecar [ "RescaleSlope" ].size() ) supersuper::header->scl_slope = static_cast < float > ( superclass::sidecar [ "RescaleSlope" ] [ 0 ] );
        if ( ( superclass::sidecar.contains ( "RescaleIntercept" ) ) && superclass::sidecar [ "RescaleIntercept" ].size() ) supersuper::header->scl_inter = static_cast < float > ( superclass::sidecar [ "RescaleIntercept" ] [ 0 ] );

        // show the sidecar so far
        // std::cout << superclass::sidecar << std::endl;

        // set cal_min and cal_max as highest and lowest nonzero values
        std::cout << "number of pixels: " << this->getdata().size() << "\n";
        auto ordered_nonzero = std::vector < value_type > ( 0 );
        for ( auto intensity: this->getdata() )
            if ( intensity != 0 ) ordered_nonzero.push_back ( intensity );
        auto nz_size = ordered_nonzero.size();
        if ( nz_size ) {
            std::sort ( ordered_nonzero.begin(), ordered_nonzero.end() );
            supersuper::header->cal_min = float ( ordered_nonzero [ size_t ( nz_size * .05 ) ] );
            supersuper::header->cal_max = float ( ordered_nonzero [ size_t ( nz_size * .95 ) ] );
            ordered_nonzero.resize ( 0 ); // does that clear the memory?
        } // if nzsize

        // assume mm as vox units, s as time units
        supersuper::header->xyz_units  = NIFTI_UNITS_MM;
        supersuper::header->time_units = ( float ( superclass::sidecar [ "RepetitionTime" ] ) ) < 3600 ? NIFTI_UNITS_SEC : NIFTI_UNITS_MSEC;

        // set slice, phase and frequency encoding directions
        // supersuper::header -> dim_info   = FPS_INTO_DIM_INFO ( sidecar [
        // "FrequencyEncodingDimension" ], sidecar [ "PhaseEncodingDimension" ],
        // sidecar [ "SlicesDimension" ] );

        if ( ( superclass::sidecar.contains ( "FrequencyEncodingDimension" ) ) && ( superclass::sidecar.contains ( "PhaseEncodingDimension" ) ) && ( superclass::sidecar.contains ( "SlicesDimension" ) ) )
            std::cout << static_cast < int > ( superclass::sidecar [ "FrequencyEncodingDimension" ] ) << "\n";
        supersuper::header->freq_dim = static_cast < int > ( superclass::sidecar [ "FrequencyEncodingDimension" ] ) + 1;
        std::cout << static_cast < int > ( superclass::sidecar [ "PhaseEncodingDimension" ] ) << "\n";
        supersuper::header->phase_dim = static_cast < int > ( superclass::sidecar [ "PhaseEncodingDimension" ] ) + 1;
        std::cout << static_cast < int > ( superclass::sidecar [ "SlicesDimension" ] ) << "\n";
        supersuper::header->slice_dim = static_cast < int > ( superclass::sidecar [ "SlicesDimension" ] ) + 1;


        // The S-form can handle more transforms than the Qform,
        // so we copy the Q-form to the S-form (not vice versa)
        //
        // we need some data from vol 0 slice 0, and vol 0 slice n-1, to get qform
        // see https://discovery.ucl.ac.uk/id/eprint/1495621

        // set Qform in NIfTI header ( mat44 is an internal nifti data type )
        mat44 m;
        m.m [ 0 ] [ 0 ] = Rnii [ 0 ] [ 0 ];
        m.m [ 0 ] [ 1 ] = Rnii [ 0 ] [ 1 ];
        m.m [ 0 ] [ 2 ] = Rnii [ 0 ] [ 2 ];
        m.m [ 0 ] [ 3 ] = Rnii [ 0 ] [ 3 ];
        m.m [ 1 ] [ 0 ] = Rnii [ 1 ] [ 0 ];
        m.m [ 1 ] [ 1 ] = Rnii [ 1 ] [ 1 ];
        m.m [ 1 ] [ 2 ] = Rnii [ 1 ] [ 2 ];
        m.m [ 1 ] [ 3 ] = Rnii [ 1 ] [ 3 ];
        m.m [ 2 ] [ 0 ] = Rnii [ 2 ] [ 0 ];
        m.m [ 2 ] [ 1 ] = Rnii [ 2 ] [ 1 ];
        m.m [ 2 ] [ 2 ] = Rnii [ 2 ] [ 2 ];
        m.m [ 2 ] [ 3 ] = Rnii [ 2 ] [ 3 ];
        m.m [ 3 ] [ 0 ] = Rnii [ 3 ] [ 0 ];
        m.m [ 3 ] [ 1 ] = Rnii [ 3 ] [ 1 ];
        m.m [ 3 ] [ 2 ] = Rnii [ 3 ] [ 2 ];
        m.m [ 3 ] [ 3 ] = Rnii [ 3 ] [ 3 ];

        std::cout << "q-form matrix:" << std::endl;
        std::cout << m.m [ 0 ] [ 0 ] << " " << m.m [ 0 ] [ 1 ] << " " << m.m [ 0 ] [ 2 ] << " " << m.m [ 0 ] [ 3 ] << " " << std::endl;
        std::cout << m.m [ 1 ] [ 0 ] << " " << m.m [ 1 ] [ 1 ] << " " << m.m [ 1 ] [ 2 ] << " " << m.m [ 1 ] [ 3 ] << " " << std::endl;
        std::cout << m.m [ 2 ] [ 0 ] << " " << m.m [ 2 ] [ 1 ] << " " << m.m [ 2 ] [ 2 ] << " " << m.m [ 2 ] [ 3 ] << " " << std::endl;
        std::cout << m.m [ 3 ] [ 0 ] << " " << m.m [ 3 ] [ 1 ] << " " << m.m [ 3 ] [ 2 ] << " " << m.m [ 3 ] [ 3 ] << " " << std::endl;

        float qb, qc, qd, qx, qy, qz, dx, dy, dz, qfac = 1;
        nifti_mat44_to_quatern ( m, &qb, &qc, &qd, &qx, &qy, &qz, &dx, &dy, &dz, &qfac );
        // supersuper::header->qform_code = 0; // if we don't want to use it
        supersuper::header->qform_code   = NIFTI_XFORM_SCANNER_ANAT;
        supersuper::header->quatern_b    = qb;
        supersuper::header->quatern_c    = qc;
        supersuper::header->quatern_d    = qd;
        supersuper::header->qoffset_x    = qx;
        supersuper::header->qoffset_y    = qy;
        supersuper::header->qoffset_z    = qz;
        supersuper::header->pixdim [ 0 ] = supersuper::header->qfac = qfac;
        // supersuper::header->sform_code = NIFTI_XFORM_SCANNER_ANAT;
        supersuper::header->sform_code = 0; // if we don't want to use it

        std::cout << "\n";
        std::cout << int ( superclass::sidecar [ "NumberOfTemporalPositions" ] ) << "\n";
        std::cout << im_size << "\n";

        std::cerr << "FINAL BEFORE HEADER:\n" << Rnii << std::endl;

        // check the header
        nifti_update_dims_from_array ( supersuper::header.get() );

        //
        // complete the JSON sidecar and write
        //
        if ( im_size.size() > 3 )
            superclass::sidecar [ "TotalAcquiredPairs" ] = std::min < int > ( im_size [ 3 ], int ( superclass::sidecar [ "NumberOfTemporalPositions" ] ) );

        return;

    } // get_metadata

    /** \brief get_metadata: 	given a std::vector of filenames (see above)
     *							use the values in the headers of
     *these files to complete the JSON sidecar and the NIfTI header.
     */
    template < class value_type >
    std::vector<std::string> bisdicom < value_type >::get_image_types( DcmDataset* dcmdata ) {

        std::vector <std::string>
            types_output;

        // if the slice can be added, for each slice we also
        // determine image type(s) and store its complex subtype
        std::string                 combined_types = getItemStringArray ( dcmdata, DCM_ImageType ), one_type;
        std::stringstream           stream_types ( combined_types );

        while ( std::getline ( stream_types, one_type, '\\' ) ) {
            types_output.emplace_back ( bis::str_toupper ( one_type ) ); // for testing complex parts
        } // while getline

        return types_output;

    }

    /** \brief is_extended: return true for Siemens MOSAIC images
      *
      * return value
      * bool == true if the DICOM is a Siemens MOSAIC file
      *
      */
    template < typename value_type >
    bool bisdicom < value_type >::is_extended () {
        if ( ! superclass::sidecar.contains ( "ExtendedDICOM" ) )
            return false;
        else
            return ( superclass::sidecar [ "ExtendedDICOM" ] == true );
    } // is_extended


    /** \brief is_mosaic: return true for Siemens MOSAIC images
      *
      * return value
      * bool == true if the DICOM is a Siemens MOSAIC file
      *
      */
    template < typename value_type >
    bool bisdicom < value_type >::is_mosaic () {
        if ( ! superclass::sidecar.contains ( "seriesCSA" ) ) return false;
        if ( ! superclass::sidecar [ "seriesCSA" ].contains ( "NumberOfImagesInMosaic" ) ) return false;
        int nMosaic = superclass::sidecar [ "seriesCSA" ] [ "NumberOfImagesInMosaic" ];
        return nMosaic > 1;
    } // is_mosaic


    /** \brief getItemString: get a string value from a given Dicom tag
     *
     * parameters:
     *
     * item:      pointer to the DICOM item that is queried
     * tagKey:    requested DICOM tag as named in DCMTK
     * position:  if the field has more than 1 values, get this position
     * searchsub: if OFTrue (default) then search into header subsequences
     *
     * return value
     * std::string with the contents of the DICOM field
     *
     */
    std::string getItemString ( DcmItem *item, const DcmTagKey& tagKey, const size_t position, const OFBool searchsub ) {
        OFString tmpstring;

        if ( item->findAndGetOFString ( tagKey, tmpstring, position, searchsub ).good() ) return std::string ( tmpstring.c_str() );
        else return "NaN";
    } // getItemString


    /** \brief getItemStringArray: get a string value from a given Dicom tag
     *
     * parameters:
     *
     * item:      pointer to the DICOM item that is queried
     * tagKey:    requested DICOM tag as named in DCMTK
     *
     * return value
     * std::string with the contents of the DICOM field
     *
     */
    std::string getItemStringArray ( DcmItem *item, const DcmTagKey& tagKey ) {
        OFString tmpstring;

        if ( item->findAndGetOFStringArray ( tagKey, tmpstring ).good() ) return std::string ( tmpstring.c_str() );
        else return "NaN";
    } // getItemStringArray


    /** \brief getItemDouble: get a float64 value from a given Dicom tag
     *
     * parameters:
     *
     * item:      pointer to the DICOM item that is queried
     * tagKey:    requested DICOM tag as named in DCMTK
     * position:  if the field has more than 1 values, get this position
     * searchsub: if OFTrue (default) then search into header subsequences
     *
     * return value
     * double with the contents of the DICOM field
     *
     */
    double getItemDouble ( DcmItem *item, const DcmTagKey& tagKey, const size_t position, const OFBool searchsub ) {
        double tmpdouble;

        if ( item->findAndGetFloat64 ( tagKey, tmpdouble, position, searchsub ).good() ) return ( tmpdouble );
        else return ( std::numeric_limits < double >::quiet_NaN() );
    } // getItemDouble


    template < typename value_type >
    bis::slicestats bis::bisdicom < value_type >::get_next_slice ( const std::string& fname, DcmDataset *dcmdata ) {

        bis::slicestats
            single_slice { .filename = fname };

        // get instance number of single file
        single_slice.innumber = static_cast < unsigned > ( std::stof ( getItemString ( dcmdata, DCM_InstanceNumber ).c_str() ) );
        // get acquisition number of single file
        single_slice.acqnumber = static_cast < unsigned > ( std::stof ( getItemString ( dcmdata, DCM_AcquisitionNumber ).c_str() ) );
        // get acquisition time of single file
        single_slice.acqtime = static_cast < float > ( std::stof ( getItemString ( dcmdata, DCM_AcquisitionTime ).c_str() ) );
        // get acquisition time of single file
        single_slice.sliloc = static_cast < float > ( std::stof ( getItemString ( dcmdata, DCM_SliceLocation ).c_str() ) );

        // position / offset from start of the slice in the current volume
        vec3 < float > slicepos;
        slicepos [ 0 ] = static_cast < float > ( std::stof ( std::string ( getItemString ( dcmdata, DCM_ImagePositionPatient, 0, 0 ).c_str() ) ) );
        slicepos [ 1 ] = static_cast < float > ( std::stof ( std::string ( getItemString ( dcmdata, DCM_ImagePositionPatient, 1, 0 ).c_str() ) ) );
        slicepos [ 2 ] = static_cast < float > ( std::stof ( std::string ( getItemString ( dcmdata, DCM_ImagePositionPatient, 2, 0  ).c_str() ) ) );

        // orientation of the slice plane (orx, ory: perpendicular sides of 1 slice in the stack)
        slice_orx [ 0 ] = static_cast < float > ( std::stof ( std::string ( getItemString ( dcmdata, DCM_ImageOrientationPatient, 0, 0 ).c_str() ) ) );
        slice_orx [ 1 ] = static_cast < float > ( std::stof ( std::string ( getItemString ( dcmdata, DCM_ImageOrientationPatient, 1, 0 ).c_str() ) ) );
        slice_orx [ 2 ] = static_cast < float > ( std::stof ( std::string ( getItemString ( dcmdata, DCM_ImageOrientationPatient, 2, 0 ).c_str() ) ) );
        slice_ory [ 0 ] = static_cast < float > ( std::stof ( std::string ( getItemString ( dcmdata, DCM_ImageOrientationPatient, 3, 0 ).c_str() ) ) );
        slice_ory [ 1 ] = static_cast < float > ( std::stof ( std::string ( getItemString ( dcmdata, DCM_ImageOrientationPatient, 4, 0 ).c_str() ) ) );
        slice_ory [ 2 ] = static_cast < float > ( std::stof ( std::string ( getItemString ( dcmdata, DCM_ImageOrientationPatient, 5, 0 ).c_str() ) ) );
        slice_norm      = slice_orx ^ slice_ory; // slice normal ( ^ gives cross product -- see bisimage_maths.hpp )

        // get position along slice normal of single file and put in tuple <4> for this file
        single_slice.slipos = ( slicepos & slice_norm ); // dot product & (see bisimage_maths.hpp)

        // if the slice position cannot be read, this slice cannot be added
        if ( ( ! std::isfinite ( single_slice.acqtime ) ) || ( ! std::isfinite ( single_slice.sliloc ) ) || ( ! std::isfinite ( single_slice.slipos ) ) ) {

            std::cout << "WARNING: position in series could not be determined, leaving the record empty!\n" << fname << std::endl;
            single_slice.acqtime = single_slice.sliloc = single_slice.slipos = std::numeric_limits<float>::quiet_NaN();

        } else {

            auto
                loose_types = get_image_types( dcmdata );
            if ( ! this->sidecar.contains ( "ImageType" ) )
                superclass::sidecar [ "ImageType" ] = loose_types;
            
            // look for magnitude or phase
            for ( auto& t: loose_types )
                if ( t == "PHASE" || t == "P" ) {
                    // pretty sure it's a phase image
                    single_slice.complex = cpart::phase;
                    break;
                } // if PHASE
            if ( single_slice.complex == cpart::unknown )
                for ( auto& t: loose_types )
                    if ( t == "MAGNITUDE" || t == "M" ) {
                        // pretty sure it's a magnitude image
                        single_slice.complex = cpart::magnitude;
                        break;
                    } // if MAGNITUDE
            if ( single_slice.complex == cpart::unknown )
                for ( auto& t: loose_types )
                    if ( t.starts_with ( "P_" ) ) {
                        // somewhat sure it's a Philips phase image
                        single_slice.complex = cpart::phase;
                        break;
                    } // if P_
            if ( single_slice.complex == cpart::unknown )
                for ( auto& t: loose_types )
                    if ( t.starts_with ( "M_" ) ) {
                        // somewhat sure it's a Philips magnitude image
                        single_slice.complex = cpart::magnitude;
                        break;
                    } // if M_

            // get the slice's b-value
            single_slice.bval = getItemDouble ( dcmdata, DCM_DiffusionBValue );

        } // if finite sliloc, slipos, acqtime

        return single_slice;

    } // get_single_slice_stats

    template < typename value_type >
    std::vector<bis::slicestats> bis::bisdicom < value_type >::get_next_mosaic_slices ( const std::string& fname, DcmDataset *dcmdata ) {

        int
            slicesinfile = superclass::sidecar [ "seriesCSA" ] [ "NumberOfImagesInMosaic" ];
        slicestats
            single_slice = get_next_slice ( fname.c_str(), dcmdata ); // some slicestats stay teh same, such as bvalue
        std::vector<bis::slicestats>
            volume_slices;

        for ( size_t scounter = 0; scounter < slicesinfile; scounter++ ) {

            // some slice records have no value in the CSA header (NULL) at the
            // start, leading to unwanted behaviour
            if ( scounter ) single_slice.acqtime += slicetimes [ scounter - 1 ];

            if ( scounter && ( superclass::sidecar [ "seriesCSA" ] [ "MrPhoenixProtocol" ] [ "SliceArray" ].contains ( "SliceAcqOrder" ) ) )
                single_slice.acqnumber  = static_cast < unsigned > ( superclass::sidecar [ "seriesCSA" ] [ "MrPhoenixProtocol" ] [ "SliceArray" ] [ "SliceAcqOrder" ] [ scounter ] );
            else single_slice.acqnumber = scounter;

            if ( scounter && ( superclass::sidecar [ "seriesCSA" ] [ "MrPhoenixProtocol" ] [ "SliceArray" ].contains ( "Pos" ) ) )
                single_slice.sliloc  = static_cast < float > ( superclass::sidecar [ "seriesCSA" ] [ "MrPhoenixProtocol" ] [ "SliceArray" ] [ "Pos" ] [ scounter ] );
            else single_slice.sliloc = scounter;

            vec3<float> slicepos;
            if ( superclass::sidecar [ "seriesCSA" ] [ "MrPhoenixProtocol" ] [ "SliceArray" ] [ "Slice" ].size() > scounter ) {
                slicepos [ 0 ]           = superclass::sidecar [ "seriesCSA" ] [ "MrPhoenixProtocol" ] [ "SliceArray" ] [ "Slice" ] [ scounter ] [ "Position" ] [ "Sag" ];
                slicepos [ 1 ]           = superclass::sidecar [ "seriesCSA" ] [ "MrPhoenixProtocol" ] [ "SliceArray" ] [ "Slice" ] [ scounter ] [ "Position" ] [ "Cor" ];
                slicepos [ 2 ]           = superclass::sidecar [ "seriesCSA" ] [ "MrPhoenixProtocol" ] [ "SliceArray" ] [ "Slice" ] [ scounter ] [ "Position" ] [ "Tra" ];
                single_slice.slipos = ( slicepos & slice_norm );
            } else {
                single_slice.slipos += scounter * voxsize [ 2 ];
            }

            volume_slices.push_back ( single_slice );

        } // for scounter

        return volume_slices;

    } // get_next_mosaic_slices

    template < typename value_type >
    void bisdicom<value_type>::get_series_data ( DcmDataset *dcmdata ) {

        // size of a / the slice: dim [ 0 ] and dim [ 1 ]
        im_size.push_back ( static_cast < int > ( std::stof ( getItemStringArray ( dcmdata, DCM_Columns ) ) ) );
        im_size.push_back ( static_cast < int > ( std::stof ( getItemStringArray ( dcmdata, DCM_Rows ) ) ) );

        superclass::sidecar [ "Columns" ] = im_size.back();
        superclass::sidecar [ "Rows" ] = im_size.back();

        // general info, image size
        superclass::sidecar [ "Modality" ] = getItemString ( dcmdata, DCM_Modality );
        superclass::sidecar [ "BitsStored" ] = static_cast < int > ( std::stof ( getItemStringArray ( dcmdata, DCM_BitsStored ) ) );
        superclass::sidecar [ "Manufacturer" ] = getItemString ( dcmdata, DCM_Manufacturer );

        auto
            loose_types = get_image_types ( dcmdata );
        this -> sidecar [ "ImageType" ] = loose_types;

        // voxel size
        float thick = static_cast < float > ( std::stof ( std::string ( getItemString ( dcmdata, DCM_SliceThickness ).c_str() ) ) );
        superclass::sidecar [ "SliceThickness" ] = thick;
        voxsize [ 0 ] = static_cast < float > ( std::stof ( std::string ( getItemString ( dcmdata, DCM_PixelSpacing, 0 ).c_str() ) ) );
        voxsize [ 1 ] = static_cast < float > ( std::stof ( std::string ( getItemString ( dcmdata, DCM_PixelSpacing, 1 ).c_str() ) ) );

        // best measure for Slice Thickness
        voxsize [ 2 ] = static_cast < float > ( std::stof ( std::string ( getItemString ( dcmdata, DCM_SpacingBetweenSlices ).c_str() ) ) );
        if ( ! isfinite ( voxsize [ 2 ] ) ) {
            voxsize [ 2 ] = thick;
        } // if no good SpacingBetweenSlices
        superclass::sidecar [ "SpacingBetweenSlices" ] = voxsize [ 2 ];
        if ( ( ! isfinite ( voxsize [ 0 ] ) ) || ( ! isfinite ( voxsize [ 1 ] ) ) || ( ! isfinite ( voxsize [ 2 ] ) ) ) {
            std::cerr << "missing voxel size,\ncannot read required info\n";
        } // if no infor about voxels

        // store the voxel size in the sidecar
        superclass::sidecar [ "VoxelSize" ] = { voxsize [ 0 ] , voxsize [ 1 ] , voxsize [ 2 ] };

        // determine phase encoding direction
        std::string phase_encoding = getItemString ( dcmdata, DCM_InPlanePhaseEncodingDirection );

        DcmSequenceOfItems *cPerFrame = NULL;
        if ( dcmdata->findAndGetSequence ( DCM_PerFrameFunctionalGroupsSequence, cPerFrame ).good() )
            superclass::sidecar [ "ExtendedDICOM" ] = true;

        // determine slice direction -- see
        // https://stackoverflow.com/questions/34782409
        if ( fabs ( slice_orx [ 0 ] ) > fabs ( slice_orx [ 1 ] ) )
            if ( fabs ( slice_ory [ 1 ] ) > fabs ( slice_ory [ 2 ] ) ) superclass::sidecar [ "SlicesDimension" ] = 2; // transverse
            else superclass::sidecar [ "SlicesDimension" ]                                                       = 1; // coronal
            else superclass::sidecar [ "SlicesDimension" ] = 0; // sagittal

        switch ( phase_encoding [ 0 ] ) {
            case 'R': // row direction    ( 0 in slice ), i.e. 0 if slice direction
                // != 0, 1 otherwise
                superclass::sidecar [ "PhaseEncodingDimension" ] = ( superclass::sidecar [ "SlicesDimension" ] > 0 ) ? 0 : 1;
                break;

            case 'C': // column direction ( 1 in slice ), i.e. 1 if slice direction
                // == 2, 2 otherwise
                superclass::sidecar [ "PhaseEncodingDimension" ] = ( superclass::sidecar [ "SlicesDimension" ] > 1 ) ? 1 : 2;
                break;

            default:
                superclass::sidecar [ "PhaseEncodingDimension" ] = -1; // e.g., 'OTHER'
        }

        // for now just setting frequency encoding dimension
        // as the one that is left after slice and phase
        superclass::sidecar [ "FrequencyEncodingDimension" ] =
            ( superclass::sidecar [ "SlicesDimension" ] == 2 )
                ? ( ( superclass::sidecar [ "PhaseEncodingDimension" ] == 0 ) ? 1 : 0 )
                : // transverse: either 0 or 1
                ( superclass::sidecar [ "SlicesDimension" ] == 1 )
                ? ( ( superclass::sidecar [ "PhaseEncodingDimension" ] == 0 ) ? 2 : 0 )
                : //    coronal: either 0 or 2
                ( superclass::sidecar [ "PhaseEncodingDimension" ] == 1 )
                ? 2
                : 1; //   sagittal: either 1 or 2

        // If the Manufacturer is Siemens, look for a CSA header
        // whose values often override those in the main DICOM tags
        if ( superclass::sidecar [ "Manufacturer" ] == "SIEMENS" )
            add_siemens_series_info ( dcmdata );

    } // get_series_data

template < typename value_type >
void bisdicom<value_type>::add_siemens_series_info ( DcmDataset *dcmdata ) {

    std::cout << "Looking for Siemens CSA header ...\n";

    const uint8_t *tmpbuffer;
    const double * tmpbuf_fd;
    unsigned long  csalength;

    // get and parse Siemens image CSA header (only for the initial slice)
    dcmdata->findAndGetUint8Array ( DcmTagKey ( 0x0029, 0x1010 ), tmpbuffer, &csalength, OFTrue ); // image data
    parseCSA ( tmpbuffer, csalength, superclass::sidecar, "imageCSA" );

    // get and parse Siemens series CSA header -- including MR Phoenix protocol
    dcmdata->findAndGetUint8Array ( DcmTagKey ( 0x0029, 0x1020 ), tmpbuffer, &csalength, OFTrue ); // series data
    parseCSA ( tmpbuffer, csalength, superclass::sidecar, "seriesCSA" );

    std::vector<std::string>
        loose_types = this->sidecar [ "ImageType" ];
    for ( auto s: loose_types )

        if ( s == "MOSAIC" ) {
            size_t mosside;

            // a useful Siemens CSA tag: number of slices in the mosaic <= (square) size of the mosaic
            int
                slicesinfile = static_cast < int > ( std::stof ( getItemStringArray ( dcmdata, DcmTagKey ( 0x0019, 0x100a ) ).c_str() ) );

            // another useful Siemens CSA tag: slice timings
            dcmdata->findAndGetFloat64Array ( DcmTagKey ( 0x0019, 0x1029 ), // acquisition times
                                              tmpbuf_fd, &csalength, // csalength now #acq
                                              OFTrue ); // MosaicRefAcqTimes

            for ( unsigned i = 0; i < csalength; i++ )

                slicetimes.push_back ( tmpbuf_fd [ i ] ); // put the times in the vector

            mosside       = std::ceil ( std::sqrt ( slicesinfile ) ); // square number of tiles in mosaic
            im_size [ 0 ] /= mosside;
            im_size [ 1 ] /= mosside;

            superclass::sidecar [ "seriesCSA" ] [ "MosaicRefAcqTimes" ]      = slicetimes;
            superclass::sidecar [ "seriesCSA" ] [ "MosaicSide" ]             = mosside;
            superclass::sidecar [ "seriesCSA" ] [ "NumberOfImagesInMosaic" ] = slicesinfile;

        } // if mosaic

} // if Siemens

    template < typename value_type >
    void bisdicom<value_type>::add_slope_intercept ( DcmDataset *gsd_data, std::vector<float>& slice_slope, std::vector<float>& slice_intercept ) {
    auto scaleinter = getItemDouble ( gsd_data, DCM_RescaleSlope );
    if ( std::isfinite ( scaleinter ) ) {
        slice_slope.push_back ( scaleinter );
        scaleinter = getItemDouble ( gsd_data, DCM_RescaleIntercept );
        slice_intercept.push_back ( scaleinter );
    } else {
        scaleinter = getItemDouble ( gsd_data, DCM_RealWorldValueSlope );
        if ( std::isfinite ( scaleinter ) ) {
            slice_slope.push_back ( scaleinter );
            scaleinter = getItemDouble ( gsd_data, DCM_RealWorldValueIntercept );
            slice_intercept.push_back ( scaleinter );
        } // if tmp2 DCM_RealWorldValueSlope
    } // if !tmp2 DCM_RescaleSlope
};



/** \brief getbinarydata: import DICOM slices/bricks/timeseries from file
 *
 *  template parameters:
 *  DataVec:        the target container (e.g., a vector<double>)
 *
 *  function parameters:
 *  nim:            pointer to a nifti_image
 *  nifti_blob:     pointer to the data buffer belonging to the nifti_image
 *
 *  filelist:       list of input dicom images
 *  bufsize:        number of pixels
 *  vec:            target container
 *
 */
template < typename DataVec >
void getbinarydata ( std::vector < std::string > file_list, unsigned bufsize, DataVec *vec ) {
    std::vector < unsigned char > buffer; // Use 8-bit storage for raw data
    size_t                        slicebytes = 0, bufferoffset  = 0;
    unsigned short                bitsStored = 8, bitsAllocated = 8, bytesAllocated = 1, pixelRepresentation = 0;

    for ( size_t im = 0; im < file_list.size(); im++ ) {
        // Step 1: Load the DICOM file and get the dataset
        DcmFileFormat dcmFile;
        OFCondition   status = dcmFile.loadFile ( file_list [ im ].c_str() );
        if ( ! status.good() ) {
            std::cerr << "Error loading DICOM file: " << status.text() << std::endl;
            continue;
        }

        DcmDataset *dataset = dcmFile.getDataset();
        if ( ! dataset ) {
            std::cerr << "Error: No dataset found in " << file_list [ im ] << std::endl;
            continue;
        }

        // Step 2: Create DicomImage for pixel extraction
        DicomImage *image = new DicomImage ( file_list [ im ].c_str() );
        if ( ! image || image->getStatus() != EIS_Normal ) {
            std::cerr << "Error creating DicomImage: " << file_list [ im ] << std::endl;
            delete image; // Clean up to prevent memory leaks
            continue;
        }

        // get stats (only for the first DICOM, we assume the rest are the same)
        if ( ! im ) {
            // Step 3: Extract metadata
            dataset->findAndGetUint16 ( DCM_BitsAllocated, bitsAllocated ); // memory used per pixel (multiple of 8)
            dataset->findAndGetUint16 ( DCM_BitsStored, bitsStored ); // information depth ( <= bitsAllocated)
            dataset->findAndGetUint16 ( DCM_PixelRepresentation, pixelRepresentation ); // 0 unsigned, 1 signed
            bytesAllocated = ( bitsAllocated + 7 ) / 8; // bytes are 8 bits

            std::cout << "Processing file: " << file_list [ im ] << "\n";
            std::cout << "Bits Allocated: " << bitsAllocated << "\n";
            std::cout << "Bits Stored: " << bitsStored << "\n";
            std::cout << "Pixel Representation: " << pixelRepresentation << "\n";

            slicebytes = image->getOutputDataSize(); // slicebytes   = #pixels *
            // bytesAllocated... (in bytes)
            buffer.resize ( slicebytes * file_list.size() ); // buffer size  = slicebytes /
            // bytesAllocated (in elements)

            std::cout << "bytes  per pixel:  " << bytesAllocated << std::endl;
            std::cout << "bytes  per slice:  " << slicebytes << std::endl;
            std::cout << "number of slices:  " << file_list.size() << std::endl;
            std::cout << "elements in buffer: " << buffer.size() << std::endl;
        }

        // Step 4: Use image->getOutputData() for pixel extraction here
        if ( ! image->getOutputData ( &buffer [ bufferoffset ], slicebytes, bitsStored, 0 ) ) {
            std::cerr << "Failed to read pixel data at buffer position " << bufferoffset << std::endl;
        }
        bufferoffset += slicebytes;

        delete image; // Clean up after extraction
    }

    // Interpret and import pixel data dynamically
    switch ( bitsAllocated ) {
        case 8:
            pixelImport < unsigned char > ( buffer.data(), bufsize, vec );
            break;
        case 16:
            if ( pixelRepresentation == 1 ) {
                pixelImport < short > ( buffer.data(), bufsize, vec );
            } else {
                pixelImport < unsigned short > ( buffer.data(), bufsize, vec );
            }
            break;
        case 32:
            if ( pixelRepresentation == 1 ) {
                pixelImport < int > ( buffer.data(), bufsize, vec );
            } else {
                pixelImport < unsigned int > ( buffer.data(), bufsize, vec );
            }
            break;
        default:
            std::cerr << "Unsupported bit depth: " << bitsAllocated << std::endl;
            break;
    }

    buffer.clear();
}


// mos  : xarray<float> of shape { mosaicH, mosaicW, T }
// vol  : xarray<float> of shape { H, W, S, T }
// NOTE: H,W,S,T are deduced automatically
template < class M, class V >
void unmosaic_into ( const M& mos, V& vol ) {
    // ---- Deduce all dimensions ----
    size_t mosaicH = mos.shape() [ 0 ];
    size_t mosaicW = mos.shape() [ 1 ];
    size_t T       = mos.dimension() > 2 ? mos.shape() [ 2 ] : 1;

    size_t H = vol.shape() [ 0 ]; // slice height  (e.g. 64 or 80)
    size_t W = vol.shape() [ 1 ]; // slice width   (e.g. 64)
    size_t S = vol.shape() [ 2 ]; // number of slices per volume

    // number of tiles (slices) per mosaic dimension
    size_t tilesX = mosaicW / W; // number of tiles horizontally
    size_t tilesY = mosaicH / H; // number of tiles vertically

    // safety check: mosaic must be large enough
    if ( tilesX * tilesY < S ) throw std::runtime_error ( "Mosaic does not contain enough tiles for all slices." );

    // ---- Unmosaic ----
    for ( size_t t = 0; t < T; t++ ) {
        for ( size_t s = 0; s < S; s++ ) {
            size_t tileX = s % tilesX; // horizontal tile index
            size_t tileY = s / tilesX; // vertical tile index

            size_t px0 = tileX * W; // pixel start X in mosaic
            size_t py0 = tileY * H; // pixel start Y in mosaic

            for ( size_t y = 0; y < H; y++ ) {
                for ( size_t x = 0; x < W; x++ ) {
                    vol ( x, y, s, t ) = mos ( py0 + y, px0 + x, t );
                }
            }
        }
    }
}

void parseProtocol ( const char *protbuffer, unsigned long protlength, json& sidecar, std::string csafield, std::string protfield ) {
    std::string       instr, lhs, rhs, stringbuffer ( ( char* ) protbuffer, protlength );
    std::stringstream sbuffer;
    sbuffer.str ( stringbuffer );

    while ( instr != "ASCCONV" ) // "### ASCCONV BEGIN ###": start of information block
        sbuffer >> instr;
    sbuffer >> instr; // BEGIN
    sbuffer >> instr; // ###

    json protocol;
    while ( instr != "###" ) {
        // "### ASCCONV END ###": end of information block

        std::getline ( sbuffer, lhs, '\n' );
        // std::cout << lhs << "\n";

        if ( lhs.find ( "__attribute__" ) == std::string::npos ) {
            // this means: not found, leaving this in makes
            // structs from arrays

            instr = lhs.substr ( 0, lhs.find ( " " ) );
            rhs   = trim ( lhs.substr ( lhs.find ( "=" ) + 1 ) );
            lhs   = trim ( lhs.substr ( 0, lhs.find ( "=" ) ) );

            if ( ( instr != "###" ) && ( instr != "" ) ) {
                // deal with LHS
                lhs = "." + lhs; // leading struct
                static const std::regex rgx_pattern ( "(\\.)[a-z]*([A-Z])" );
                lhs = std::regex_replace ( lhs, rgx_pattern, "$1$2" ); // remove lowercase letters before field
                std::replace ( lhs.begin(), lhs.end(), '.', '/' ); // turn dot to path -> nlohmann makes struct
                std::replace ( lhs.begin(), lhs.end(), '[', '/' ); // turn bracket to path -> nlohmann makes array
                std::replace ( lhs.begin(), lhs.end(), ']', '/' ); // and numbers -> indices, accounting for gaps
                lhs = std::regex_replace ( lhs, std::regex ( "//" ), "/" ); // empty index/struct -> core dump
                lhs.erase ( lhs.find_last_not_of ( "/" ) + 1 ); // remove leading lowercase
                json::json_pointer key { lhs };

                // deal with RHS
                errno = 0;
                char *test;
                auto  ftest = strtof ( rhs.c_str(), &test );

                if ( ! errno )
                    if ( ftest == floor ( ftest ) ) protocol [ key ] = static_cast < int > ( ftest );
                    else
                        protocol [ key ] = static_cast < int > ( roundf ( ftest * 1000000. ) ) / 1000000.;
                else protocol [ key ] = trim ( rhs );

                // if ( lhs.find ( "SliceAcqOrder" ) != std::string::npos )
                //	std::cout << std::setw(4) << protocol [ "SliceArray" ] << "lhs:
                //" << lhs << ", instr: " << instr << ", rhs: " << rhs << ", ftest: " <<
                //ftest << "\n";
            } // if instr not empty
        } // if line not about array attributes
    } // while instr not ###

    if ( instr == "###" ) // that should be on the last line
        sidecar [ csafield ] [ protfield ] = protocol;
        // std::cout << "Siemens CSA parsed successfully\n";
    else std::cout << "Siemens CSA: left with instr " << instr << "\n";

    return;
} // parseProtocol

void parseCSA ( const unsigned char *csabuffer, unsigned long csalength, json& sidecar, std::string jsonfield ) {
    // based on
    // https://github.com/neurodebian/spm12/blob/master/spm_dicom_headers.m#L383
    std::string       stringbuffer ( ( char* ) csabuffer, csalength );
    std::stringstream sbuffer;
    sbuffer.str ( stringbuffer );

    unsigned csa_ver        = 1;
    char     csav [ 4 + 1 ] = { 0 , 0 , 0 , 0 };
    sbuffer.read ( csav, 4 );
    if ( std::string ( csav ) == "SV10" ) {
        // csa2 -> read even further
        csa_ver = 2;
        sbuffer.read ( csav, 4 ); // read 4 more bytes (should be 4b,3b,2b,1b)
    } else // csa1 -> go back to start
        sbuffer.seekg ( 0, sbuffer.beg );
    sidecar [ jsonfield ] [ "CSA_headertype" ] = csa_ver;
    // std::cout << "0. determined version, position " << sbuffer.tellg() << "\n";

    uint32_t num_tags;
    sbuffer.read ( ( char* ) &num_tags, 4 );
    // std::cout << "1. determined #tags(" << num_tags << "), position " <<
    // sbuffer.tellg() << "\n";

    uint32_t them;
    if ( ( num_tags < 1 ) || ( num_tags > 128 ) ) {
        std::cerr << "number of CSA elements below 1 or above 128\n";
        return;
    } else {
        sbuffer.read ( ( char* ) &them, 4 );
        if ( them != 'M' ) {
            // if next CSA character is 'M'
            std::cerr << "CSA did not dontain the expected 'M'\n";
            return;
        } // if 'M'
    } // if num_tags
    // std::cout << "2. read 'M', position " << sbuffer.tellg() << "\n";

    char tagname [ 64 + 1 ], // character array to read each tag's name
         vr [ 4 + 1 ], // character array to read tag representation
         *   val; // pointer to store (variable-length) values
    uint32_t ni0 = 0; // number of items of the 1st tag

    // process each tag 0 -- the name of the CSA header field
    for ( uint32_t t = 0; t < num_tags; t++ ) {
        // we need to read at least 100 bytes ( 64 + 20 + 16 ) to the next value
        if ( ( t < ( num_tags - 1 ) ) && ( 100 + ( long unsigned ) ( sbuffer.tellg() ) ) >= csalength ) {
            std::cout << "remaining CSA block too small";
            break;
        }

        // read 64 bytes -> tag name
        tagname [ 64 ] = 0;
        vr [ 4 ]       = 0;
        sbuffer.read ( ( char* ) &tagname, 64 );
        std::string tagstr ( tagname );
        // std::cout << "\t   tag " << t << " name: " << tagstr << "\n";
        // std::cout << "\t3. tag name (64) read, position " << sbuffer.tellg() <<
        // "\n";

        // read 20 bytes
        uint32_t vm, dt, ni, mm;
        sbuffer.read ( ( char* ) &vm, 4 ); // value multiplicity
        sbuffer.read ( ( char* ) &vr, 4 ); // value representation
        std::string tagrep ( vr, 3 );
        sbuffer.read ( ( char* ) &dt, 4 ); // value representation in syngo
        sbuffer.read ( ( char* ) &ni, 4 ); // number of items
        sbuffer.read ( ( char* ) &mm, 4 ); // check: should be 77 (ASCI for 'M')
        // std::cout << "\t   vm " << vm << ", vr " << vr;
        // std::cout <<    ", dt " << dt << ", ni " << ni << ", M " << mm << "\n";
        // std::cout << "\t4. 5 more 4-byte words (20) read, position " <<
        // sbuffer.tellg() << "\n";

        // dt 3:   // DS -- decimal string
        // dt 4:   // FD -- floating point double
        // dt 5:   // FL -- floating point (single)
        // dt 6:   // IS -- integer string
        // dt 7:   // SL -- signed long
        // dt 8:   // SS -- signed short
        // dt 9:   // UL -- unsigned long
        // dt 10:  // US -- unsigned short
        bool numvalue = ( ( dt >= 3 ) && ( dt <= 10 ) ) ? true : false;

        // used in CSA1 (see below)
        if ( ! t ) ni0 = ni;

        // process each item -- the values
        uint32_t                    itemlen;
        std::vector < std::string > values;
        std::vector < double >      numvalues;

        for ( uint32_t i = 0; i < ni; i++ ) {
            // std::cout << "\t\t   ";
            // read 4 int32 (numbers of values in item), store in itemlen
            for ( uint32_t k = 0; k < 4; k++ ) {
                // apparently first {P itemlen 77 Q} for some P,Q
                sbuffer.read ( ( char* ) &mm, 4 ); // check: should be 77 (ASCI for 'M')
                if ( ( k == 0 ) && ( csa_ver == 1 ) )
                    itemlen = mm - ni0; // see
                // https://github.com/neurodebian/spm12/blob/master/spm_dicom_headers.m#L438
                if ( ( k == 1 ) && ( csa_ver == 2 ) ) itemlen = mm;
                // std::cout << "mm " << mm << ", ";
            } // for k
            // std::cout << "\n\t\t5. 4 item-specific 4-byte words (16) read, itemlen
            // " << itemlen << ", position " << sbuffer.tellg() << "\n";

            // if the item size takes us past the end of the CSA block, adjust item
            // length
            if ( sbuffer.tellg() > long ( csalength - itemlen ) ) {
                std::cerr << "tried to read past end of CSA block, changing item size from " << itemlen;
                itemlen = csalength - sbuffer.tellg();
                std::cerr << " to " << itemlen << "\n";
            }

            // read the value as a char array then string
            val             = new char[ itemlen + 1 ];
            val [ itemlen ] = 0;
            sbuffer.read ( val, itemlen );
            if ( itemlen > 0 ) {
                if ( ( tagstr == "MrProtocol" ) || ( tagstr == "MrPhoenixProtocol" ) )
                    parseProtocol ( val, itemlen, sidecar, jsonfield, tagstr );
                else {
                    std::string       itemval ( val );
                    std::stringstream parsed_item;
                    if ( numvalue ) numvalues.push_back ( std::stod ( trim ( itemval ) ) );
                    else values.push_back ( trim ( itemval ) );
                }
            } // if itemlen
            delete[] val;

            // put value in sidecar
            switch ( values.size() ) {
                case 0:
                    break;
                case 1:
                    if ( numvalue ) sidecar [ jsonfield ] [ tagname ] = numvalues [ 0 ];
                    else sidecar [ jsonfield ] [ tagname ]            = values [ 0 ];
                    break;
                default:
                    if ( numvalue ) sidecar [ jsonfield ] [ tagname ] = numvalues;
                    else sidecar [ jsonfield ] [ tagname ]            = values;
                    break;
            } // switch itemlen

            // read some bytes into array 'vr' to align with 4-byte address
            uint32_t remain = ( ( sizeof ( uint32_t ) - ( itemlen % sizeof ( uint32_t ) ) ) % sizeof ( uint32_t ) );
            sbuffer.read ( vr, remain );
            // std::cout << "now read up until position " << sbuffer.tellg() << "\n";;
        } // for i (tag items)
    } // for t (tags)

    // check
    auto check = true;
    if ( check ) {
        std::ofstream ofile ( "/tmp/" + jsonfield + ".json" );
        ofile << std::setw ( 4 ) << sidecar [ jsonfield ] << std::endl;
        ofile.close();
    }

    return;
} // parseCSA

} // namespace bis

#endif // BISDICOMIMAGE_HPP_INCLUDED
