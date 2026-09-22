#include "bisdicomimage.hpp"
#include <xtensor-fftw/basic.hpp>
#include <xtensor/containers/xarray.hpp>
#include <xtensor/core/xmath.hpp>
#include <nlohmann/json.hpp>

#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <complex>
#include <cstdlib>
#include <cmath>
#include <filesystem>

using value_type = float;
using Image      = bis::bisnifti<value_type>;
using json       = nlohmann::json;


// FFT configuration (with defaults)

struct FFTConfig {
    int         axis      = 2;      // slice axis (0=x, 1=y, 2=z)
    bool        gzip      = true;   // gzip output
    std::string prefix    = "";     // output prefix (empty = derive from input)
    bool        log_scale = false;  // false: raw linear magnitude (for further calc / ifft)
                                     // true:  log1p(magnitude) (nicer to look at, not invertible)
};

static FFTConfig load_fft_config ( const std::string& path ) {
    FFTConfig cfg;
    if ( path.empty() ) return cfg;
    std::ifstream f ( path );
    if ( !f.is_open() ) {
        std::cerr << "Warning: cannot open FFT config " << path << ", using defaults.\n";
        return cfg;
    }
    json j = json::parse ( f );
    if ( j.contains ( "axis"      ) ) cfg.axis      = j [ "axis"      ];
    if ( j.contains ( "gzip"      ) ) cfg.gzip      = j [ "gzip"      ];
    if ( j.contains ( "prefix"    ) ) cfg.prefix    = j [ "prefix"    ].get<std::string>();
    if ( j.contains ( "log_scale" ) ) cfg.log_scale = j [ "log_scale" ];
    return cfg;
}


// Temporal FFT configuration (4D: x,y,z,t -> per-voxel FFT along t)

struct TFFTConfig {
    bool        gzip      = true;   // gzip output
    std::string prefix    = "";     // output prefix (empty = derive from input)
    bool        log_scale = false;  // false: raw linear magnitude (for further calc / ifft)
                                     // true:  log1p(magnitude) (nicer to look at, not invertible)
};

static TFFTConfig load_tfft_config ( const std::string& path ) {
    TFFTConfig cfg;
    if ( path.empty() ) return cfg;
    std::ifstream f ( path );
    if ( !f.is_open() ) {
        std::cerr << "Warning: cannot open TFFT config " << path << ", using defaults.\n";
        return cfg;
    }
    json j = json::parse ( f );
    if ( j.contains ( "gzip"      ) ) cfg.gzip      = j [ "gzip"      ];
    if ( j.contains ( "prefix"    ) ) cfg.prefix    = j [ "prefix"    ].get<std::string>();
    if ( j.contains ( "log_scale" ) ) cfg.log_scale = j [ "log_scale" ];
    return cfg;
}


// Command representation

enum class OpCode {
    FIN, FOUT, ADD, MUL, MEAN, STD, FFT, TFFT, HELP, UNKNOWN
};

struct Command {
    OpCode      op;
    std::string arg;   // filename, scalar, or JSON config path
};


// Parse one flag

static Command parse_one ( const std::string& flag, const std::string& arg = "" ) {
    if ( flag == "-i"    || flag == "--in"   ) return { OpCode::FIN,  arg };
    if ( flag == "-o"    || flag == "--out"  ) return { OpCode::FOUT, arg };
    if ( flag == "-add"  || flag == "--add"  ) return { OpCode::ADD,  arg };
    if ( flag == "-mul"  || flag == "--mul"  ) return { OpCode::MUL,  arg };
    if ( flag == "-mean" || flag == "--mean" ) return { OpCode::MEAN, arg };
    if ( flag == "-std"  || flag == "--std"  ) return { OpCode::STD,  arg };
    if ( flag == "-fft"  || flag == "--fft"  ) return { OpCode::FFT,  arg };
    if ( flag == "-tfft" || flag == "--tfft" ) return { OpCode::TFFT, arg };
    if ( flag == "--help"                    ) return { OpCode::HELP, ""  };
    return { OpCode::UNKNOWN, flag };
}


// Validate before running

static bool check_loaded ( bool loaded, const std::string& op ) {
    if ( !loaded ) { std::cerr << op << ": no image loaded yet.\n"; return false; }
    return true;
}

static bool validate ( const std::vector<Command>& cmds ) {
    bool has_input = false;
    for ( const auto& c : cmds ) {
        if ( c.op == OpCode::FIN     ) has_input = true;
        if ( c.op == OpCode::UNKNOWN ) { std::cerr << "Unknown flag: " << c.arg << "\n"; return false; }
        if ( ( c.op == OpCode::ADD || c.op == OpCode::MUL ) && c.arg.empty() ) {
            std::cerr << "-add/-mul require an argument.\n"; return false;
        }
    }
    if ( !has_input ) { std::cerr << "No input file specified (-i).\n"; return false; }
    return true;
}


// Print usage

static void print_usage () {
    std::cout << "Usage: combis [options]\n\n"
              << "Options:\n"
              << "  -i,    --in   <file>        input NIfTI file\n"
              << "  -o,    --out  <file>         output NIfTI file\n"
              << "  -add,  --add  <val|file>     add scalar or image\n"
              << "  -mul,  --mul  <val|file>     multiply by scalar or image\n"
              << "  -mean, --mean [dim]           mean (global, or along dim)\n"
              << "  -std,  --std  [dim]           sample std dev (global, or along dim)\n"
              << "  -fft,  --fft  [config.json]  2D slice FFT -> magn + phase NIfTIs\n"
              << "  -tfft, --tfft [config.json]  4D per-voxel FFT along time -> magn + phase NIfTIs\n"
              << "  --help                        show this message\n\n"
              << "FFT config JSON keys (all optional):\n"
              << "  axis      : slice axis (default: 2 = z) [-fft only]\n"
              << "  gzip      : true/false (default: true)\n"
              << "  prefix    : output filename prefix (default: derived from input)\n"
              << "  log_scale : true/false (default: false = raw magnitude, for further\n"
              << "              calc/ifft; true = log1p magnitude, nicer to look at but\n"
              << "              not invertible)\n";
}


// Helpers

static bool try_scalar ( const std::string& s, value_type& out ) {
    char* end = nullptr;
    out = static_cast<value_type> ( std::strtod ( s.c_str(), &end ) );
    return ( end != s.c_str() && *end == '\0' );
}

static std::string strip_extensions ( const std::string& path ) {
    // strip .nii.gz or .nii
    std::filesystem::path p ( path );
    std::string stem = p.stem().string();
    if ( p.extension() == ".gz" )
        stem = std::filesystem::path ( stem ).stem().string();
    return ( std::filesystem::path ( path ).parent_path() / stem ).string();
}


// FFT operation

static int do_fft ( Image* curr, xt::xarray<float>& xdata,
                    const std::string& input_path,
                    const std::string& config_path ) {

    FFTConfig cfg = load_fft_config ( config_path );

    auto sizes = xdata.shape();
    if ( cfg.axis < 0 || (size_t)cfg.axis >= sizes.size() ) {
        std::cerr << "FFT: axis " << cfg.axis << " out of range.\n"; return 1;
    }

    // bring the slice axis to the last position so the loop below always
    // works on xt::all(), xt::all(), z regardless of which axis was configured
    xt::xarray<float> xmoved = xt::moveaxis ( xdata, cfg.axis, 2 );
    auto msizes = xmoved.shape();
    size_t nslices = msizes [ 2 ];

    xt::xarray<float> magn_moved  = xt::zeros<float> ( msizes );
    xt::xarray<float> phase_moved = xt::zeros<float> ( msizes );

    std::cout << "FFT: 2D slice-wise along axis " << cfg.axis
              << " (" << nslices << " slices)\n";

    for ( size_t z = 0; z < nslices; z++ ) {
        xt::xarray<float> slice = xt::view ( xmoved, xt::all(), xt::all(), (int)z );

        auto fft_slice = xt::fftw::fft2 ( xt::xarray<std::complex<float>> ( slice ) );

        // fftshift: roll by half size on each axis
        auto shifted = xt::roll ( xt::roll ( fft_slice, msizes[0]/2, 0 ), msizes[1]/2, 1 );

        // raw magnitude is needed for any further calculation (e.g. ifft) since
        // log1p is not invertible without precision loss; log1p is only for
        // display, where linear magnitude is dominated by the DC spike and
        // crushes everything else into visual noise
        if ( cfg.log_scale ) {
            xt::view ( magn_moved, xt::all(), xt::all(), (int)z ) = xt::log1p ( xt::abs ( shifted ) );
        } else {
            xt::view ( magn_moved, xt::all(), xt::all(), (int)z ) = xt::abs ( shifted );
        }
        xt::view ( phase_moved, xt::all(), xt::all(), (int)z ) = xt::angle ( shifted );
    }

    // move the slice axis back to its original position
    xt::xarray<float> magn_data  = xt::moveaxis ( magn_moved,  2, cfg.axis );
    xt::xarray<float> phase_data = xt::moveaxis ( phase_moved, 2, cfg.axis );

    // determine output prefix
    std::string base = cfg.prefix.empty() ? strip_extensions ( input_path ) : cfg.prefix;
    std::string ext  = cfg.gzip ? ".nii.gz" : ".nii";

    std::string magn_path  = base + "_fft_magn"  + ext;
    std::string phase_path = base + "_fft_phase" + ext;

    // write magnitude
    std::cout << "writing magnitude -> " << magn_path << "\n";
    curr->import_xarray ( magn_data );
    curr->write ( magn_path );

    // write phase
    std::cout << "writing phase     -> " << phase_path << "\n";
    curr->import_xarray ( phase_data );
    curr->write ( phase_path );

    // write output JSON log
    std::string log_path = base + "_fft_log.json";
    json log;
    log [ "input"       ] = input_path;
    log [ "fft_type"    ] = "2D slice-wise";
    log [ "magn_scale"  ] = cfg.log_scale ? "log1p" : "linear";
    log [ "axis"        ] = cfg.axis;
    log [ "nslices"     ] = nslices;
    log [ "dims"        ] = { sizes[0], sizes[1], sizes[2] };
    log [ "output_magn" ] = magn_path;
    log [ "output_phase"] = phase_path;
    std::ofstream log_f ( log_path );
    log_f << log.dump ( 2 ) << "\n";
    std::cout << "log               -> " << log_path << "\n";

    return 0;
}


// Temporal FFT operation (4D: x,y,z,t -> per-voxel FFT along t)

static int do_tfft ( Image* curr, xt::xarray<float>& xdata,
                     const std::string& input_path,
                     const std::string& config_path ) {

    if ( xdata.dimension() != 4 ) {
        std::cerr << "TFFT: requires a 4D volume (x,y,z,t), got "
                  << xdata.dimension() << "D.\n";
        return 1;
    }

    TFFTConfig cfg = load_tfft_config ( config_path );

    auto   sizes = xdata.shape();
    size_t nt    = sizes [ 3 ];

    xt::xarray<float> magn_data  = xt::zeros<float> ( sizes );
    xt::xarray<float> phase_data = xt::zeros<float> ( sizes );

    std::cout << "TFFT: per-voxel FFT along time axis (" << nt << " timepoints)\n";

    // no fftshift here: this is a 1D per-voxel frequency spectrum (DC-first),
    // not a 2D image meant for visual centering like -fft
    for ( size_t x = 0; x < sizes [ 0 ]; x++ ) {
        for ( size_t y = 0; y < sizes [ 1 ]; y++ ) {
            for ( size_t z = 0; z < sizes [ 2 ]; z++ ) {
                xt::xarray<float> tcourse = xt::view ( xdata, x, y, z, xt::all() );

                auto fft_t = xt::fftw::fft ( xt::xarray<std::complex<float>> ( tcourse ) );

                if ( cfg.log_scale ) {
                    xt::view ( magn_data, x, y, z, xt::all() ) = xt::log1p ( xt::abs ( fft_t ) );
                } else {
                    xt::view ( magn_data, x, y, z, xt::all() ) = xt::abs ( fft_t );
                }
                xt::view ( phase_data, x, y, z, xt::all() ) = xt::angle ( fft_t );
            }
        }
    }

    // determine output prefix
    std::string base = cfg.prefix.empty() ? strip_extensions ( input_path ) : cfg.prefix;
    std::string ext  = cfg.gzip ? ".nii.gz" : ".nii";

    std::string magn_path  = base + "_tfft_magn"  + ext;
    std::string phase_path = base + "_tfft_phase" + ext;

    // write magnitude
    std::cout << "writing magnitude -> " << magn_path << "\n";
    curr->import_xarray ( magn_data );
    curr->write ( magn_path );

    // write phase
    std::cout << "writing phase     -> " << phase_path << "\n";
    curr->import_xarray ( phase_data );
    curr->write ( phase_path );

    // write output JSON log
    std::string log_path = base + "_tfft_log.json";
    json log;
    log [ "input"        ] = input_path;
    log [ "fft_type"     ] = "temporal, per-voxel (last axis)";
    log [ "magn_scale"   ] = cfg.log_scale ? "log1p" : "linear";
    log [ "ntimepoints"  ] = nt;
    log [ "dims"         ] = { sizes[0], sizes[1], sizes[2], sizes[3] };
    log [ "output_magn"  ] = magn_path;
    log [ "output_phase" ] = phase_path;
    std::ofstream log_f ( log_path );
    log_f << log.dump ( 2 ) << "\n";
    std::cout << "log               -> " << log_path << "\n";

    return 0;
}


// Execute pipeline

static int execute ( const std::vector<Command>& cmds ) {
    Image*            curr        = nullptr;
    xt::xarray<float> xdata;
    bool              loaded      = false;
    std::string       input_path;

    for ( const auto& cmd : cmds ) {
        switch ( cmd.op ) {

        case OpCode::FIN: {
            std::cout << "reading " << cmd.arg << "\n";
            delete curr;
            curr       = new Image ( cmd.arg, bis::DO_READ_DATA );
            xdata      = curr->export_xarray();
            input_path = cmd.arg;
            loaded     = true;
            break;
        }

        case OpCode::FOUT: {
            if ( !check_loaded ( loaded, "-o" ) ) return 1;
            std::cout << "writing " << cmd.arg << "\n";
            curr->import_xarray ( xdata );
            curr->write ( cmd.arg );
            break;
        }

        case OpCode::ADD: {
            if ( !check_loaded ( loaded, "-add" ) ) return 1;
            value_type scalar;
            if ( try_scalar ( cmd.arg, scalar ) ) {
                std::cout << "adding scalar " << scalar << "\n";
                xdata += scalar;
            } else {
                std::cout << "adding image " << cmd.arg << "\n";
                Image other ( cmd.arg, bis::DO_READ_DATA );
                xdata += other.export_xarray();
            }
            break;
        }

        case OpCode::MUL: {
            if ( !check_loaded ( loaded, "-mul" ) ) return 1;
            value_type scalar;
            if ( try_scalar ( cmd.arg, scalar ) ) {
                std::cout << "multiplying by scalar " << scalar << "\n";
                xdata *= scalar;
            } else {
                std::cout << "multiplying by image " << cmd.arg << "\n";
                Image other ( cmd.arg, bis::DO_READ_DATA );
                xdata *= other.export_xarray();
            }
            break;
        }

        case OpCode::MEAN: {
            if ( !check_loaded ( loaded, "-mean" ) ) return 1;
            if ( cmd.arg.empty() ) {
                std::cout << "global mean: " << xt::mean ( xdata )() << "\n";
            } else {
                size_t dim = std::stoul ( cmd.arg );
                if ( dim >= xdata.dimension() ) {
                    std::cerr << "-mean: dim " << dim << " out of range.\n"; return 1;
                }
                std::cout << "mean along dim " << dim << "\n";
                xdata = xt::mean ( xdata, { dim } );
            }
            break;
        }

        case OpCode::STD: {
            if ( !check_loaded ( loaded, "-std" ) ) return 1;
            if ( cmd.arg.empty() ) {
                auto   m = xt::mean ( xdata )();
                size_t N = xdata.size();
                auto   v = xt::mean ( xt::pow ( xdata - m, 2 ) )() * N / ( N - 1 );
                std::cout << "global std (sample): " << std::sqrt ( v ) << "\n";
            } else {
                size_t dim = std::stoul ( cmd.arg );
                if ( dim >= xdata.dimension() ) {
                    std::cerr << "-std: dim " << dim << " out of range.\n"; return 1;
                }
                std::cout << "std along dim " << dim << " (sample)\n";
                // keep_dims: without it, mean drops the reduced axis and xdata - m
                // broadcasts right-aligned (NumPy-style), silently subtracting
                // against the wrong axis unless dim happens to be axis 0.
                // m must be a concrete xarray, not auto: chaining the unevaluated
                // keep_dims reducer through xdata - m -> pow -> mean segfaults
                xt::xarray<float> m   = xt::mean ( xdata, { dim }, xt::keep_dims );
                size_t N   = xdata.shape() [ dim ];
                xdata = xt::sqrt ( xt::mean ( xt::pow ( xdata - m, 2 ), { dim } )
                                   * (float)N / (float)( N - 1 ) );
            }
            break;
        }

        case OpCode::FFT: {
            if ( !check_loaded ( loaded, "-fft" ) ) return 1;
            int ret = do_fft ( curr, xdata, input_path, cmd.arg );
            if ( ret != 0 ) return ret;
            break;
        }

        case OpCode::TFFT: {
            if ( !check_loaded ( loaded, "-tfft" ) ) return 1;
            int ret = do_tfft ( curr, xdata, input_path, cmd.arg );
            if ( ret != 0 ) return ret;
            break;
        }

        case OpCode::HELP:
            print_usage();
            delete curr;
            return 0;

        default:
            break;
        }
    }

    delete curr;
    std::cout << "done.\n";
    return 0;
}


// main

int main ( int argc, char* argv[] ) {

    if ( argc < 2 ) { print_usage(); return 0; }

    std::vector<Command> cmds;

    for ( int i = 1; i < argc; ) {
        std::string flag = argv [ i++ ];

        bool needs_arg = ( flag == "-i"   || flag == "--in"  ||
                           flag == "-o"   || flag == "--out" ||
                           flag == "-add" || flag == "--add" ||
                           flag == "-mul" || flag == "--mul" );

        bool opt_arg   = ( flag == "-mean" || flag == "--mean" ||
                           flag == "-std"  || flag == "--std"  ||
                           flag == "-fft"  || flag == "--fft"  ||
                           flag == "-tfft" || flag == "--tfft" );

        if ( needs_arg ) {
            if ( i >= argc ) { std::cerr << flag << " requires an argument.\n"; return 1; }
            cmds.push_back ( parse_one ( flag, argv [ i++ ] ) );
        } else if ( opt_arg ) {
            std::string maybe_arg;
            if ( i < argc ) {
                std::string next = argv [ i ];
                // for -fft: accept .json files as optional arg
                bool is_json   = next.size() > 5 && next.substr ( next.size()-5 ) == ".json";
                value_type dummy;
                if ( is_json || try_scalar ( next, dummy ) ) { maybe_arg = next; ++i; }
            }
            cmds.push_back ( parse_one ( flag, maybe_arg ) );
        } else {
            cmds.push_back ( parse_one ( flag ) );
        }
    }

    if ( !validate ( cmds ) ) return 1;
    return execute ( cmds );
}