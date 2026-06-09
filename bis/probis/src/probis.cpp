#include "bisdicomimage.hpp"
#include "bismaxtree.hpp"
#include <xtensor-fftw/basic.hpp>
#include <cstdlib>
#include <zip.h>



enum class OS { Linux, Mac, Windows };

//Translate the macros to C++ at a single point in the application
#if defined(__linux__) || defined(__gnu_linux__) || defined(__unix__)
constexpr OS the_os = OS::Linux;
#elif defined(WIN32) || defined(_WIN32) || defined(__WIN32__) || defined(WIN64) || defined(_WIN64) || defined(__WIN64__)
constexpr OS the_os = OS::Windows;
#elif defined(APPLE) || defined(_APPLE) || defined(__APPLE__)
constexpr OS the_os = OS::Mac;
#endif



using namespace bis;



// forward declaration for a helper function
std::vector < std::filesystem::path > fullpath_extract ( std::filesystem::path dicomsdir, 
							 std::filesystem::path dicomzip );



// running the tests
int main ( int argc, char* argv[] )
{

  std::string mnidir;
  std::cout << "detected OS:\t";
  if constexpr (the_os == OS::Linux) {
    std::cout << "Linux\n\n";
    if ( const char* rootdir = std::getenv( "FSLDIR"   ) )
		mnidir = std::string ( rootdir ) + "/data/standard";
  	else
  		mnidir = "/tmp";
  }
  else if constexpr (the_os == OS::Mac) {
    std::cout << "MacOS\n\n";
    if ( const char* rootdir = std::getenv( "FSLDIR"   ) )
      mnidir = std::string ( rootdir ) + "/data/standard";
    else
    	mnidir = "/tmp";
  }
  else if constexpr (the_os == OS::Windows) {
    std::cout << "Windows\n\n";
    if ( const char* rootdir = std::getenv( "usrlocal" ) )
      mnidir =  std::string ( rootdir ) + "/data_standard";
    else
	  mnidir = "C:\\Temp";
  }

  std::cout << "hello from canabis! \n";

  auto 
    // maths section
    do_2d	  = false,	// test 2D vectors & matrices
    do_3d	  = false,	// test 3D vectors & matrices  ( only tested if do_2d )
    do_4d	  = false,	// test 3D vectors & matrices  ( only tested if do_3d )
    // nifti section
    do_nifti   = true,	// test nifti file interactions
    do_matmani = false,	// test dimensionality reducer ( uses nifti too )
    // bids / dicom section
    do_dicom   = true,	// test dicom import
    // advanced analyses
    do_maxtree = false;	// test maxtree

  ////////////////////////////////////////
  // 1.
  //
  // Test vectors and matrices
  //


  if ( do_2d || do_3d || do_4d ) {

    // vectors		
    v12 <float>
      v2_1 = { { 1, 1 } },
      v2_2 ( v2_1 );

    if ( do_2d ) {	

      std::cout << "2D\nvector v2_1: \t";
      std::cout << v2_1 << "\n";

      std::cout << "vector v2_2: \t" << v2_2 << " \n";
      std::cout << "v2_2 + 2 v2_1: \t" << v2_2 + v2_1 * float(2.) << " \n";
			
      // matrices		
      m22<float>
	m2_1 = { { 1, 2 }, { 2, 1 } },
	m2_2 ( - m2_1 );
				
      m2_2 ( 0, 0 ) = m2_1 ( 0, 0 );
      m2_2 ( 1, 1 ) += 4;
				
      std::cout << "matrix  m2_1: \n" <<				   m2_1   << " \n";
      std::cout << "inverse m2_1: \n" << xt::linalg::inv ( m2_1 ) << " \n";
			
      auto e2_1 = xt::linalg::eig ( m2_1 );
      std::cout << "eigenvalues and -vectors\n";
      std::cout << "values \n" << std::get<0> ( e2_1 ) << "\n";
      std::cout << "vectors\n" << std::get<1> ( e2_1 ) << "\n";
			
      std::cout << "matrix  m2_2: \n" <<				   m2_2   << " \n";
      std::cout << "inverse m2_2: \n" << xt::linalg::inv ( m2_2 ) << " \n";			
			
      auto e2_2 = xt::linalg::eig ( m2_2 );
      std::cout << "eigenvalues and -vectors\n";
      std::cout << "values \n" << std::get<0> ( e2_2 ) << "\n";
      std::cout << "vectors\n" << std::get<1> ( e2_2 ) << "\n";
									
    }
		
    if( do_3d || do_4d ) {

      // vectors
      v13<float> 
	v3_1 = { { 1, 1, 30 } };

      if (do_3d) {

	std::cout << "3D\nvector v3_1: \t";
	std::cout << v3_1 << " \n";

	auto v3_2(v3_1);
	v3_2 += 1.;
	std::cout << "vector v3_2: \t" << v3_2 << " \n";
	std::cout << "v3_2 + 2 v3_1: \t" << v3_2 + v3_1 * float(2.) << " \n";
		
	// matrices
	m33<float> 
	  m3_1 = { { 0, 1, 0 }, 
		   { 1, 1, 0 }, 
		   { 0, 1, 1 } };
		 
	std::cout << "matrix m3_1:  \n" << m3_1 << " \n";
	std::cout << "inverse m3_1: \n" << xt::linalg::inv ( m3_1 ) << " \n";
				
	auto e3_1 = xt::linalg::eig ( m3_1 );
	std::cout << "eigenvalues and -vectors\n";
	std::cout << "values \n" << std::get<0> ( e3_1 ) << "\n";
	std::cout << "vectors\n" << std::get<1> ( e3_1 ) << "\n";
			
	m33<float>
	  m3_2 = m3_1 + m3_1;
	m3_2 ( 0, 2 ) = -1;

	std::cout << "matrix m3_2: \n " << m3_2 << " \n";
	std::cout << "inverse m3_2: \n" << xt::linalg::inv ( m3_2 ) << " \n";

      }
		
      if ( do_4d ) {

	// vectors
	v14<float> v4_1 = { { 1, 1, 30, 40 } };

	std::cout << "4D\nvector v4_1: \t";
	std::cout << v4_1 << " \n";

	auto 
	  v4_2 ( v4_1 );
	v4_2 += 1.;
	std::cout << "vector v4_2:   \t" << v4_2 << " \n";
	std::cout << "v4_2 + 2 v4_1: \t" << v4_2 + v4_1 * float(2.) << " \n";

	// matrices
	m44<float> 
	  m4_1 { { 1,  0,  0, -1 }, 
		 { 0,  1,  0,  0 }, 
		 { 0,  0,  1,  0 }, 
		 { 0,  0,  0,  1 } };
	 
	std::cout << "matrix m4_1:  \n" << m4_1 << " \n";
	std::cout << "inverse m4_1: \n" << xt::linalg::inv ( m4_1 ) << " \n";
			
	// auto m4_2 ( m4_1 );
	m44<float> 
	  m4_2 { { 1,  0,  2,  1 }, 
		 { 0,  2,  0,  2 }, 
		 { 2,  0,  3,  0 }, 
		 { 1,  2,  0,  4  } };

	std::cout << "matrix m4_2:  \n" << m4_2 << " \n";
	std::cout << "inverse m4_2: \n" << xt::linalg::inv ( m4_2 ) << " \n";
				
	auto e4_2 = xt::linalg::eig ( m4_2 );
	std::cout << "eigenvalues and -vectors\n";
	std::cout << "values \n" << std::get<0> ( e4_2 ) << "\n";
	std::cout << "vectors\n" << std::get<1> ( e4_2 ) << "\n";

      } // if do_4d

    } // if do_3d

  } // if do_2d



  if ( true ) { //do_matmani ) {

    ////////////////////////////////////////
    // 2.
    //
    // Export nifti pixels as xtensors, do some wild stuff and then save the result
    //

    bisimage <int> 
      image4d;									// empty bisimage,
            
    image4d.reshape ( { 2, 3, 4, 5 } );				//		- resize to 2x3x4x5 ( 120 elements )
    std::vector <int> values ( 120 );							// 		- make a vector of values
    std::iota ( values.begin(), values.end(), 0 );	// 		- fill it with indices
    image4d.import_vector ( values );							// 		- and put them in
    std::cout << image4d.export_vector() << std::endl;			//        show the contents
    std::cout << "4d layout:\n";
    std::cout << image4d << "\n";
    std::cout << "element  ( 1, 2, 3 ) : " << image4d  ( 1, 2, 3 )  << std::endl;	// demonstrate access
    std::cout << "element [{ 0, 1, 2 }]: " << image4d [ {0, 1, 2} ] << std::endl;	//             access Mk. 2
    auto xarray_4d = image4d.export_xarray();		// export to xtensor
    std::cout << "4d xarray\n";
    std::cout << xarray_4d << "\n";
    for ( auto i: {0,1,2,3} )						// show sums along dimensions
      std::cout << i << std::endl << xt::sum ( xarray_4d, {i} ) << std::endl;
            
  }



  if ( do_nifti ) {
    ////////////////////////////////////////
    // 1.
    //
    // Test NIfTI I/O
    //

    // first we would like to know
    std::cout << "checking whether we have zlib support for reading NIfTI: ";
    if ( nifti_compiled_with_zlib() )
      std::cout << "yes\n";
    else
      std::cout << "no\n";

    std::string 
  		test_infile   ( mnidir +   "/MNI152_T1_1mm.nii.gz"         ),
  		test_outfile1 (      "/tmp/MNI152_T1_1mm_float.nii.gz"     ),
  		test_outfile2 (      "/tmp/MNI152_T1_1mm_float_fft.nii.gz" );
    std::cout << "loading " << test_infile  << " ..." << std::endl;

  	// load a well-known nifti
    bisnifti<float>
  		test_image ( test_infile, bis::DO_READ_DATA );

  	// save with different data type
    test_image.setniidatatype ( NIFTI_TYPE_FLOAT32 );
    std::cout << "writing " << test_outfile1 << " with float32 pixels ..." << std::endl;
    test_image.write ( test_outfile1 );

  	// do 2D FFTs on the slices (2D -> need to loop)
  	xt::xarray <float>
  	  		test_data = test_image.export_xarray();
  	auto
  		sizes = test_data.shape();
  	for ( size_t z = 0; z< sizes[2]; z++ ) {
  		xt::xarray <float>
			slice = xt::view ( test_data, xt::all(), xt::all(), z );
  		auto
  			fft_slice =
  				xt::fftw::fft2 ( xt::xarray<std::complex<float>> ( slice ) );
  		xt::view ( test_data, xt::all(), xt::all(), z ) =
  			xt::roll(xt::roll( xt::cast<float>(xt::log(xt::abs(fft_slice))), sizes[0]/2, 0), sizes[1]/2, 1);
  	}
  	test_image.import_xarray ( test_data );

  	std::cout << "writing " << test_outfile2 << " as the real parts of slice FFTs  ..." << std::endl;
	test_image.write ( test_outfile2 );
  	std::cout << " done." << std::endl;
  }
	  


  if ( do_dicom ) {

    ////////////////////////////////////////
    // 2.
    //
    // Test DICOM I/O
    //
    // Find zip-files of dicoms in <bis directory>/data/dicom
    // and extract and convert each of them. Pixel array sizes,
    // coordinate spaces, bvecs and bvals can then be checked.
		
    // first find the bis directory from which we were called
    auto 
      mypath = std::filesystem::path ( ROOTDIR ),
      dicomsdir = mypath;
  	dicomsdir += "/data/dicom";
		
    std::vector < std::filesystem::path > 
      dicomzips;
    for ( auto& possible_zip: std::filesystem::recursive_directory_iterator ( dicomsdir ) )
      if ( ( possible_zip.path().extension() == ".zip" ) && 
	   ( possible_zip.path().filename() != "philipsDicom.zip" ) && 
	   ( possible_zip.path().filename() != "siemensDicom.zip" ) )
	dicomzips.push_back ( possible_zip.path() );		

    // print which ZIP files of DICOM series have been found
    for ( auto f: dicomzips ) std::cout << f << "\n";

    for ( auto dicomzip: dicomzips ) {
			
      // test the most difficult one
      // dicomzip = std::string ( ROOTDIR ) + "/data/dicom/siemensDicom/asl_asl/ASL_Recon.zip";
      // dicomzip = std::string ( ROOTDIR ) + "/data/dicom/siemensDicom/swi_part_mag/3D_SWI_run-1.zip";
      // dicomzip = std::string ( ROOTDIR ) + "/data/dicom/siemensDicom/anat_FLAIR/3D_T2_FLAIR_Sagittal-6__run-1.zip";
      // dicomzip = std::string ( ROOTDIR ) + "/data/dicom/siemensDicom/dwi_dwi/MRI_DTI_MR-EPAD-SingleShell-DTI48-19_.zip";
      // dicomzip = std::string ( ROOTDIR ) + "/data/dicom/philipsDicom/dwi_dwi/DTI48dir_SENSE_run-1.zip";
      // dicomzip = std::string ( ROOTDIR ) + "/data/dicom/philipsDicom/swi_part_mag/swi_0_6x0_6_SENSE_run-1.zip";
      // dicomzip = std::string ( ROOTDIR ) + "/data/dicom/philipsDicom/anat_FLAIR/MRI_3D_Flair_MR-3d_flair_SAG_3d_flair_SAG_SENSE.zip";
      std::cout << "unpacking " << dicomzip << "... " << std::endl;
			
      auto 
	dicomlist = fullpath_extract ( dicomsdir, dicomzip );
      auto 
	counter = 0;
      auto 
	dicomtest = dicomzip;
				
      // list files (optional)
      bool listfiles = false;
      if ( listfiles )
	for ( auto v: dicomlist )
	  printf ( "dicom %04d in %s: %s\r", counter++, dicomsdir.c_str(), v.c_str() );

      // find the first dicom (assuming there's one series in the ZIP file) 
      DcmFileFormat 
	dcmfile;
      for ( counter = 0; auto v: dicomlist ) {
	if ( dcmfile.loadFile ( v.c_str() ).good() )
	  break;
	counter++;
      }
			
      std::string 
	dcmslice = dicomlist[counter].string();
      std::cout << "converting: " << dcmslice << "... " << std::endl;	
			
      // make a dicom object of this DICOM's series and write as a bids image
      bis::bisdicom<unsigned short> test_dicom ( dcmslice );
      std::cout << "data shape: " << test_dicom.shape() << std::endl;
      std::cout << "data strides: " << test_dicom.strides() << std::endl;
      std::cout << "seriesCSA: " << test_dicom.get_sidecar ( "seriesCSA" ) << std::endl;

      std::string 
	newname = dcmslice.substr ( 0, dcmslice.find_last_of('.') ) + ".nii.gz";
      std::cout << "writing: " << newname << "... " << std::endl;	
      test_dicom.write ( newname );   
			
    if ( false ) { // dicomzip == dicomtest ) {
	std::cout << "Using the test file " << dicomtest << ", 1 DICOM conversion only.";
	break;
      } else {

    std::cout << "Waiting for the next DICOM? Press a key: ";
	std::getchar();
	usleep( 500000 );
      }
			
    } // for dicomzip
	
  } // if do_dicom
	


  if ( do_maxtree ) {

    ////////////////////////////////////////
    // 2.
    //
    // Test maxtree -- for doing mathematical morphology
    //

    std::cout << "FSL directory: " << bis::getenv( "FSLDIR" ) << std::endl;

    std::string mri_name ( mnidir + "/MNI152_T1_2mm.nii.gz" );
    std::cout << "loading " << mri_name << " ..." << std::endl;
    bisnifti<unsigned short> 
      mri_data ( mri_name, bis::DO_READ_DATA );						// load as nifti image
    std::cout << "building maxtree ..." << std::endl;
    bismaxtree<unsigned short> mri_mt (	mri_data,						// image of which to build the maxtree
					8,								// number of levels ( test image: 4 )
					2 * mri_data.shape().size(),	// type of connectivity (4|8 for 2D, 6|26 for 3D)
					"Berger" );						// method ( "Berger" works, hopefully will add others)

    bisimage < unsigned short >
      mri_labels ( mri_mt );											// first cast maxtree to bisnifti: labels -> voxels
    bisnifti < unsigned short > 
      nifti_labels ( mri_labels );									// then cast bisimage to bisnifti (minimal header info!)
    nifti_labels.write ( "/tmp/mri_mt.nii.gz" );

    mri_mt.addattr ( "mass" );

    auto cnum = 0;
    std::cout << "writing mask of component " << cnum << " and kids ..." << std::endl;	
    auto 
      mri_set = mri_mt.setpoints ( 1, 0, DO_SORT, DO_LEVEL );			// auto: output type setpoints() fixed
    bisnifti < unsigned short >											// not auto: cast bisimage to bisnifti
      nifti_set ( mri_set );		
    nifti_set.write ( "/tmp/mri_mask.nii.gz" );

  }



  return 0;
	
}



std::vector < std::filesystem::path > fullpath_extract ( std::filesystem::path dicomsdir, 
							 std::filesystem::path dicomzip ) {
															 
  std::vector < std::filesystem::path > 
    file_list;

  int  
    zip_err = 0;
  auto 
    zip_archive = zip_open ( dicomzip.string().c_str(), 0, &zip_err );
  auto  
    files_total = zip_get_num_entries ( zip_archive, ZIP_FL_UNCHANGED );
  struct zip_stat
    zst;
	
  // init the zip archive stats, including its list of files
  zip_stat_init ( &zst );
	
  // extract all files from the list
  for ( int i = 0; i < files_total; i++ ) {
		
    auto 
      file_in_zip = zip_fopen_index ( zip_archive, i, 0 );
		
    if ( file_in_zip ) {

      // init the archived file's stats,, including its name and uncompressed size
      zip_stat_index ( zip_archive, i, 0, &zst );
      std::string
	fname ( zst.name );								
      auto 
	*contents = new char [ zst.size ];
      auto 
	inpath = dicomsdir;			

      // get the current name -- assume files in directories occur after them in the list
      inpath += ( "/tmp/" + fname );
			
      // if directory (trailing '/') create that, if file extract it
      if ( *fname.rbegin() == '/' )
	std::filesystem::create_directories ( inpath );				
      else {
	zip_fread ( file_in_zip, contents, zst.size );
	if ( std::ofstream ( inpath , std::ofstream::binary ).write( contents, zst.size ) )
	  file_list.push_back( inpath );
      } // if file not dir
				
      // free the space used for extraction
      delete [] contents;
				
    } // if file_in_zip
		
  } // for i	

  return ( file_list );

}



