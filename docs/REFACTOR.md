# Refactor record: ADP_EM

The program this repository documents was maintained in the `sbg` tree and published as the
self-contained "Version 0.0" commit on `main` (2026-12-23), where `adpem` and `adpem_opt` sit next
to their own copies of every library they use (`libtools`, `libpdb`, `libvolume`, `libfrm`,
`libbessel`), two vendored command-line parsers (`src/cmdl`, `src/tclap`), three utility programs
(`pdb`, `pdb2vol`, `rmsd`), one Eclipse CDT generated makefile per module and configuration, and
`compile_adpem.mon` to drive them. Before that the public repository held documentation only: from
its first commit (2024-06-19) to the last documentation commit before the sources arrived, its tree is `README.md`, `TUTORIAL.md`, `CHIMERA_plugin.md` and
`assets/`, 15 files and no source. The refactored version is now the `main` branch: two program
directories, `src/adpem` and `src/adpem_opt`, one `CMakeLists.txt`, and a golden-output gate, with the
libraries, the parser and the utilities coming from `chaconlib` at a pinned commit. The rule over the
whole period was that no change may alter functionality, so the crash and uninitialised-memory fixes
below are the only edits that touch what the programs print, and each of them is recorded against a
regenerated reference. On 2026-12-31 the public `main` was force-pushed to this branch, so the old
"Version 0.0" tip is no longer a branch head and the quick start clones `main`.

## Baseline

| | |
|---|---|
| Original state | the "Version 0.0" commit (2026-12-23, the self-contained sbg tree, the tip of `main` until 2026-12-31); the repository itself starts on 2024-06-19 and held documentation only until then |
| Build before | Eclipse CDT generated makefiles per module and configuration (`src/<module>/Release_gcc`, `Release_intel`), run by `compile_adpem.mon` over `libtools libpdb libvolume libfrm libBessel adpem pdb pdb2vol rmsd adpem_opt` |
| Version now | `main` (force-pushed onto the `cleanup/phase6` line on 2026-12-31). On 2027-01-01 the history was squashed into a single commit, so the commits this record describes are no longer in git; they are identified below by date and content. |
| chaconlib pin | `4877186` (`ADP_CHACONLIB_TAG`, full `48771863ff67ff46a94fa73511c704f24be0396e`) |

The two lineages were separate. The `cleanup` branch started from the documentation-only tree and
took just the program sources in on 2026-12-22, from `sbg` commit `c0441c1`; `main` received the
whole self-contained tree a day later as "Version 0.0". The sources they each carried were the
same files: `adpem.cpp`, `opt.h` and `adpem_opt/main.cpp` had identical blob hashes in both. So nothing was deleted on this branch to make the refactor; the shared code simply never
arrived here, because it lives in chaconlib.

## What moved out

The table is the difference between the self-contained tree on `main` and this branch, and where each
group now lives.

| What | Where it went | Why |
|---|---|---|
| `src/libtools` (20 files), `src/libpdb` (66), `src/libvolume` (53), `src/libfrm` (28), `src/libbessel` (14) | chaconlib `src/`, fetched by CMake | one copy for every chaconlab program; these were duplicates of what FRODOCK, IMOD, IMODFIT, korpm and rcd each carried, so one fix had to be applied several times |
| `src/cmdl` (19 files) and `src/tclap` (25) | gone; the command line moved to chaconlib's `chacon::cli`, on upstream TCLAP (1.2.5 from 2026-12-29, 1.6.0 from 2027-01-02) vendored in chaconlib | one parser for the family, neither of the two copies maintained |
| `src/pdb`, `src/pdb2vol`, `src/rmsd` | chaconlib `apps/`, still built here (since the move to CMake, 2026-12-23) | the same utilities IMODFIT and FRODOCK build; `voltool` was added to that set on 2026-12-28, GCC only, as in IMODFIT |
| the code that used to be compiled inside each program | chaconlib `src/libadp`, built here twice, once with the flags of `adpem` and once with those of `adpem_opt` | shared between the two programs |
| `compile_adpem.mon`, every `.cproject`, `.project`, `.settings` and `Release_*/makefile`, and the `includes/` symlinks to the library headers | gone, replaced by `CMakeLists.txt` | one build description per repository |
| the vendored `nlopt.h`/`nlopt.hpp` and the prebuilt `libnlopt` of the sbg tree (not in the GitHub tree) | gone with the move to CMake (2026-12-23); `find_path`/`find_library` take headers and library from one installation | a header from one build paired with a library from another is a silent ABI mismatch |
Nothing else moved in. The repository keeps `src/adpem`, `src/adpem_opt`, the inputs under
`tests/golden/data/`, the shipped `bin/` binaries and the documentation, 41 tracked files in all.

## Build system

One `CMakeLists.txt`, `cmake_minimum_required(VERSION 3.18)`, no `install()` rules.

* Executables go to `ADP_BIN_DIR`, which defaults to `bin/` of the repository. The GCC flavour names
  them `adpem_gcc`, `adpem_opt_gcc`, `pdb2vol_gcc`, `voltool_gcc`, `rmsd_gcc`, `pdbtool_gcc`; the
  Intel flavour drops the `_gcc` suffix. `voltool` is built only in the GCC flavour, because it never
  had an Intel configuration.
* The static libraries stay in `<build dir>/lib`. `libadp` is compiled twice, as `adp` and `adp_opt`,
  because the two programs had different flags and the library is not a separate target in the old
  build either.
* Flags are per target, taken from the sbg makefiles (commit `c0441c1`), and
  `CMAKE_CXX_FLAGS_<CONFIG>` are emptied so CMake adds nothing of its own.
* Two deliberate departures from those makefiles: no `-U_FORTIFY_SOURCE` (it only hid a `libpdb`
  overflow that chaconlib fixes), and the GCC programs link dynamically instead of `-static`, which
  needs static runtimes and a static `libnlopt` that conda and most distributions do not ship.
* Options: `ADP_INTEL`, `ADP_USE_ENV_FLAGS`, `ADP_BIN_DIR`, `ADP_CHACONLIB_TAG`.
* Dependencies: NLopt (`nlopt.hpp` and `libnlopt`) and single-precision FFTW3 (`fftw3.h` and
  `libfftw3f`), both through `find_path`/`find_library`; MKL replaces FFTW in the Intel build.

Rules that exist to protect the numbers:

* `ADP_USE_ENV_FLAGS` is `OFF` and clears `CXXFLAGS`, `CFLAGS`, `CPPFLAGS` and `LDFLAGS` before
  `project()`, because `project()` reads the environment during compiler detection and an `unset`
  below it would be inert. Without it an active conda environment injects its own `-march` and
  changes the results.
* `ADP_INTEL` selects `icpx` before `project()` and asserts `CMAKE_CXX_COMPILER_ID MATCHES "Intel"`
  after it, since the compiler is frozen at `project()`.
* The Intel flavour does not pass `-fp-model=precise`. icpx keeps its default `-fp-model=fast`, which
  is why it has its own golden reference rather than a shared one: the last digits differ between
  compilers, and a reference recorded with one toolchain says nothing about another.

## Code changes

**Split of `adpem`'s `main()` (2026-12-23).** `main()` was 2415 lines. It is now the class
`Fitting` (`src/adpem/fitting.h`), whose methods are the steps of the program, split across
`maps.cpp` (input and filters), `search.cpp` (harmonics and the five search modes, one function per
translation shared by the modes and their own for the two FFT ones), `refine.cpp` (off-lattice
refinement and duplicate removal) and `output.cpp` (solutions); `options.cpp` reads the command line.

**Split of `adpem_opt` (2026-12-29).** The first split gave `CCOPT` (about 260 lines) three helpers,
`buildBFSTable`, `proteinWeight` and `maskedCorrelation`, and moved the bulky parts of `main()` into
`readFixedPdbs` and friends. The second split `readMovingPdbs` into `loadMovingPdb`,
`lowResolutionMap`, `averageMovingPdb` and `correlateMovingPdb`, and the setup into `readEmMap` and
the steps after it. A third did the same to `adpem`'s `parseOptions` (about 300 lines): the TCLAP
definitions stay, and the checks that follow became `hasVolumeExtension`, `setInputType`,
`checkVolumeOptions`, `readPdbInputs`, `readPdbList`, `setReferenceFile`, `limitPeakCounts` and
`printRunSummary`. Same statements in the same order, so the floating-point evaluation and the output
order are unchanged.

**Clean-up (2026-12-28 to 2026-12-30).** Two commits of 2026-12-28 renamed rude and obscene identifiers,
comments and debug file names. On 2026-12-29 commented-out code was removed (every file token-identical
once comments are stripped), then the variables GCC reports as unused and an orphan comment, and the
command line moved to `chacon::cli`.

**Buffer bounds (2026-12-30).** Name buffers were fixed-size (60 or 256 bytes) and filled
with `strcpy()` from the command line, so long paths overflowed them: the positional map and structure
names, `-o`, `-R`, `-T`, `-D`, `-W`, the single PDB input (`new char[60]`), each name read from a `-m`
list (`fscanf("%s")` into 50 bytes) and the extension check (`char[10]`). The copies are bounded now,
and chaconlib's long-path fix of 2026-12-30, taken here the same day, fixed the same class of overflow in the shared code.

## Behaviour changes

These are the fixes of crashes, hangs and uninitialised memory that the owner accepted. Everything
else in the history leaves the hashes alone.

| Change | Date | New reference |
|---|---|---|
| `adpem -m` deleted each structure before its refinement and the FFT searches copied it: segmentation fault. It is deleted at the end of its turn, and the map average and, with `--fast`, the resampled map are reset between structures, so results no longer depend on the order of the list. | 2026-12-23 | updated in the same commit; the 360 hashes that did not depend on the defect are unchanged |
| `adpem -R` computed the RMSD from a structure it had already deleted: segmentation fault. With `--no_save` the structure is now moved too. | 2026-12-23 (same commit) | same commit |
| `adpem -T` read its header into a buffer 8 bytes too small, and a file it could not open was not an error. | 2026-12-23 (same commit) | covered only by the missing-file error; no original `-T` file exists (see `ISSUES.md`) |
| `adpem_multi.log` wrote rows past the end of the list; with `--nrm 8` rows 9 and 10 held garbage. | 2026-12-23 (same commit) | same commit |
| `adpem_opt` used `average1`, `average2` and `dim_vol` before setting them, so "Final dimensions ... voxels", "EM map avg" and the per-structure "avg ... sig ... CC" were printed from uninitialised memory, and the final CC differed by 0.001 (0.783 against 0.782). | 2026-12-23 (same commit) | the statistics, previously masked, are now compared |
| `-f 2` (kernel Laplacian) was never implemented: the FFT, radial and full searches read `vol_lo_backup`, which is only set for filters 0 and 1, so the run crashed in `search_fft()` on a NULL volume. Any value other than 0 or 1 is now an error at parse time. | 2026-12-30 | case `filter2`, regenerated on 2026-12-30 in both the gcc and the Intel reference |
| `adpem_opt` left the last atom of every `--fixed` structure out of the fixed density (`j < pdbAN-1`). With `--fixed` the printed Initial CC, Final CC and the refined pose move in the last digits. Runs without `--fixed` are unchanged. | 2026-12-30 | cases `opt_fix_cc` and `opt_fix_lap`, regenerated with `filter2` |
| A map whose origin is off the grid now has its three start indices at zero in the `.mrc` header (bytes 20 to 27); the rest of the file is the same. From chaconlib's review fixes. | 2026-12-30 | 17 `.mrc` hashes renewed in both references |

The three chaconlib pin updates after that, all on 2026-12-30 and ending at the commit that became
`b50a8ba`, regenerated no reference. In particular the Ile/Val valence-angle change that moved rcd's numbers
does not reach ADP_EM, which never reads those angles.

## Bugs left in place

`ISSUES.md` records the defects that were deliberately not fixed, because a fix would change what the
programs do. Two are open. `opt-lcc-sign`: with the Laplacian filter `adpem_opt` prints "Initial CC"
with its sign changed, the value the optimiser minimises, while without the filter it prints the right
sign. `opt-ccopt`: `CCOPT()` exists to fit the form factors, is called only from commented-out lines,
and reads `d->pdb[i]` with `i` uninitialised, so it cannot work as it stands. All of them are in the
original sbg sources.

One entry is stale: `opt-fixed-last-atom` still describes the `--fixed` loop stopping at `pdbAN-1`,
which was fixed on 2026-12-30 and which the current `src/adpem_opt/main.cpp` confirms
(`for (int j=0;j<pdbAN;j++)`). It should be moved to the fixed section of that file.

## How the refactor was verified

`VERIFICATION.md` is the record. The original is the "Version 0.0" `main` tree built with its own driver
script, with the library directory renamed `libBessel` to `libbessel`, a `g++` wrapper to drop
`-static`, `-lnlopt_gcc` mapped to the conda NLopt, and fortify off; both it and HEAD were run through
`tests/golden/check.sh -b`. HEAD passes its own reference. The original produces 471 hashes and
differs from that reference in 78 of them, and every difference has a cause: the crashes of `-m`, `-R` and
`-T nofile`, and the `adpem_opt` figures printed from uninitialised memory. The owner considers the
refactor correct.

The harness itself (`tests/golden/README.md`) simulates the maps from the 1MLC receptor and ligand of
FRODOCK's test set with `pdb2vol`, pins `time()` with an `LD_PRELOAD` stub because `-s 0` and `-s 3`
seed their random rotations with it, strips the progress bar and the elapsed times, and hashes every
file each case writes plus its normalised transcript. It covers the five translational searches with
and without the Laplacian filter, bandwidth, `--off`, `--fast`, `-b`, `--noBFW`, `--cutoff2`, `-C`,
`--no_save`, thresholds and list sizes, `-f 2`, map-in-map fitting, resampled maps, several structures
in every search mode in both orders, the RMSD to a reference, and `adpem_opt` with one and two
structures, fixed structures and both filters. Not covered: `-T` with a real file, and the nucleotide
and heteroatom weight chains of `CCOPT`, which no input reaches.

## Records elsewhere

* `chaconlib/REPO_DESIGN.md`: the repository layout, the placement rules and the pin table.
* `chaconlib/DIVERGENCES.md`: the verdict for every shared file whose copies had diverged.
* `ISSUES.md`: defects found, the open ones and the ones the refactor fixed.
* `VERIFICATION.md`: the equivalence record summarised above.
* `tests/golden/README.md`: what the harness runs, what it normalises, and the lineage of each reference.
* `src/README.md`: which chaconlib component each program uses, and how to build either flavour.

## Fresh clone check (2026-12-30)

Checked on a machine that had never held this code: a login node of the Ladon cluster,
AlmaLinux 9.9, CMake 3.31.8, g++ 11.5.0. Cloned from the public remote on branch `cleanup`, after the last chaconlib pin update of 2026-12-30,
then the
quick start as this README writes it, and then the quick-start example with the binary that build
produced. Configure was given `-DCMAKE_PREFIX_PATH=<prefix>` because the node ships no development
packages for FFTW3, LAPACK/BLAS, ARPACK or NLopt; that prefix came from conda-forge, and running
the programs needed its `lib` on `LD_LIBRARY_PATH`. Result: the default build exits 0 and produces 39 executables. The quick-start pair runs from a scratch directory: `pdb2vol_gcc` simulates the 10 A map of `tests/golden/data/lig.pdb` and `adpem_gcc` fits that structure back into it, recovering the pose it came from and writing `adpEM0001.pdb`.
