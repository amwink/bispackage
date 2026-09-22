# bis — Brain Image Statistics

C++ tools for brain image analysis, built on `xtensor`/`xtensor-fftw` with
NIfTI and DICOM I/O.

## Structure

The `bis/` directory contains three sub-projects:

| Sub-project | Description | Maintainer |
|---|---|---|
| `canabis` | Core image library (`bisimage`, `bisniftiimage`, `bisdicomimage`, ...): NIfTI/DICOM I/O, the `xt::xarray` import/export layer, and basic vector/matrix maths. | Alle Meije Wink |
| `probis` | Test/demo program exercising `canabis` (NIfTI I/O checks, a small FFT demo). | Alle Meije Wink |
| `combis` | Command-line tool for image calculations, built on `canabis`. | Chiara Razzetta |

## Building

```
cmake --preset=debug --fresh
cmake --build --preset=build-debug
```

Release builds use `--preset=release` / `--preset=build-release`. See the
top-level `CMakeLists.txt` for details.

## combis

`combis` provides scriptable image operations from the command line:

- `-add`, `-mul` — add/multiply by a scalar or another image
- `-mean`, `-std` — global or per-axis mean / sample standard deviation
- `-fft` — 2D slice-wise FFT, writing magnitude and phase to separate NIfTIs
- `-tfft` — per-voxel FFT along the time axis, for 4D volumes

Run `combis --help` for the full option list. FFT/TFFT behavior (slice axis,
gzip output, raw vs. log-scaled magnitude) is configured via a JSON file —
see `fft_config.json` and `tfft_config.json` at the repository root for
examples.
