# ADP sources

- `adpem/`: `adpem`, exhaustive 6D fitting. `adpem.cpp` has `main()` and the order of the steps,
  which are the methods of the class `Fitting` (`fitting.h`): `maps.cpp` (input and filters),
  `search.cpp` (harmonics and the five search modes), `refine.cpp` (off-lattice refinement,
  duplicates), `output.cpp` (solutions). `options.cpp` reads the command line.
- `adpem_opt/main.cpp`: `adpem_opt`, simultaneous local refinement of several structures.

Everything else comes from [chaconlib](https://github.com/chaconlab/chaconlib), fetched by CMake
at a fixed commit (`ADP_CHACONLIB_TAG`):

| chaconlib | Used for | Also used by |
|---|---|---|
| `libadp` | refinement scores (CC, Laplacian CC), solution lists | only ADP_EM |
| `libfrm` | spherical harmonics, rotational correlation | FRODOCK, FRODOCK_tools |
| `libvolume` | maps, filters, masks | FRODOCK, IMOD, IMODFIT, rcd |
| `libpdb`, `libtools` | structures, random numbers, timers | all |
| `libtools/include/split.h` | list arguments of `adpem_opt` | FRODOCK, IMODFIT |
| `libtools/include/indicator.h` | progress bar of `adpem` | Korp |
| `cli` (`chacon::cli`, on top of TCLAP) | command line (`adpem`, `adpem_opt`) | all |
| `apps/pdb2vol`, `apps/rmsd`, `apps/pdb` | the utilities built next to `adpem` | FRODOCK, IMODFIT; IMOD, IMODFIT, korpm; those and Korp |
| `apps/voltool` | map processing (GCC build only) | IMODFIT |

## Build

Needs CMake 3.18+, a C++ compiler, NLopt and single-precision FFTW3.

```
cmake -B build-gcc -DCMAKE_PREFIX_PATH=<prefix with nlopt and fftw3f>
cmake --build build-gcc -j
```

- `-DFETCHCONTENT_SOURCE_DIR_CHACONLIB=/path/to/chaconlib`: local chaconlib.
- `-DADP_BIN_DIR=<dir>`: where the executables go (default `bin/`).
- `-DADP_INTEL=ON`: icpx and MKL. Tested with icpx 2026.2.1 and MKL 2026.2.2 from conda; the
  environment is described in rcd's `tests/golden/README.md`. The conda MKL has no `fftw3.h`, so
  `CMAKE_PREFIX_PATH` must also hold one (FFTW3 is not linked):

  ```
  export PATH=<intel env>/bin:$PATH MKLROOT=<intel env>
  cmake -B build-intel -DADP_INTEL=ON -DCMAKE_PREFIX_PATH=<prefix with nlopt and fftw3.h>
  ```

The programs came from the sbg tree (gitlab.com/chaconlab/sbg, commit c0441c1). The flags are
those of its makefiles, with two changes: no `-U_FORTIFY_SOURCE` (it hid a libpdb overflow that
chaconlib fixes), and the GCC programs link dynamically (the old `-static` needs static runtimes
and a static libnlopt).

`tests/golden/check.sh` compares the output with that of the original sources. Known defects are
in `ISSUES.md`.
