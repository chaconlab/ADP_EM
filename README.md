# ADP_EM

A multiresolution rigid-body fitting tool that uses spherical harmonics to effectively speed up the rotational part of the fitting search
This tool makes it possible to accurately dock atomic structures into low-resolution electron-density maps in times ranging from seconds to a few minutes. 

-J.I. Garzón, J.A. Kovacs, R. Abagyan, and P. Chacón. (2007) ADP_EM: Fast exhaustive multi-resolution docking for high-throughput coverage. Bioinformatics. 23(4):427-33<a href="http://www.ncbi.nlm.nih.gov/pubmed/17150992"><img src="https://chaconlab.org/images/publications/pubmed.jpg" alt="abs" border="0" /></a> <a href="https://chaconlab.org/PDF/2007_adp_em.pdf"><img src="https://chaconlab.org/images/publications/acrobaticon4.gif" alt="pdf" border="0" /></a></p>

Here we give a brief overview of the necessary steps to run the program, but we strongly encourage you to follow the tutorials. The user guide is partitioned into three levels of usage: i) Basic single fitting, ii) multiple fitting iii) Advanced options


## Quick start

The CMake-based build is on `main`:

```bash
git clone https://github.com/chaconlab/ADP_EM.git
cd ADP_EM
cmake -S . -B build
cmake --build build -j
```

This builds `adpem` (exhaustive 6D fitting), `adpem_opt` (simultaneous local refinement of several
fitted structures) and the utilities `pdb2vol`, `voltool`, `rmsd` and `pdbtool`. The GCC build writes
them to `bin/` as `adpem_gcc`, `adpem_opt_gcc`, `pdb2vol_gcc`, `voltool_gcc`, `rmsd_gcc` and
`pdbtool_gcc`; the Intel build drops the `_gcc` suffix, and `voltool` is GCC only. There is no
`install` step. The user guide below writes the program as `adp_em`; substitute `adpem_gcc`, or
`adpem` in the Intel build.

The smoke test simulates a map from a structure with `pdb2vol` and fits that structure back into it,
using the inputs that ship in `tests/golden/data/`. Run it from the repository root, in a scratch
directory so nothing is written into the clone:

```bash
REPO=$PWD
mkdir -p /tmp/adpem-smoke && cd /tmp/adpem-smoke
cp "$REPO/tests/golden/data/lig.pdb" .
"$REPO/bin/pdb2vol_gcc" lig.pdb lig10.mrc 10 3
"$REPO/bin/adpem_gcc" lig10.mrc lig.pdb 8 0.01 10 -n 4 -s 2 -f 1
```

It takes a couple of seconds and prints the four saved solutions with their Euler angles, translation
and correlation. The first is the pose the map was simulated from, with `Corr` 0.999, and is written to
`adpEM0001.pdb`.

chaconlib, which carries the libraries, the command-line parser and the utilities, is fetched at
configure time at the commit in `ADP_CHACONLIB_TAG`, so the first configure needs network. An existing
checkout can be used with `-DFETCHCONTENT_SOURCE_DIR_CHACONLIB=<path>`.

## Requirements

| Dependency | Needed for | Notes |
|---|---|---|
| CMake 3.18 or newer | configure | `cmake_minimum_required(VERSION 3.18)` |
| A C++ compiler | everything | GCC `g++` by default; Intel oneAPI `icpx` with `-DADP_INTEL=ON` |
| chaconlib | `libadp`, `libfrm`, `libvolume`, `libpdb`, `libtools`, `chacon::cli`, and `apps/pdb2vol`, `apps/voltool`, `apps/rmsd`, `apps/pdb` | fetched by CMake `FetchContent` at `ADP_CHACONLIB_TAG`; override the source with `-DFETCHCONTENT_SOURCE_DIR_CHACONLIB=<path>` |
| NLopt | `adpem`, `adpem_opt` | `find_path(nlopt.hpp)` and `find_library(nlopt)`, so headers and library must come from one installation. `sudo apt install libnlopt-cxx-dev`, `conda install -c conda-forge nlopt`, or `-DCMAKE_PREFIX_PATH=<prefix>` |
| FFTW3, single precision | `adpem`, `adpem_opt`, `pdb2vol`, `voltool` | `find_path(fftw3.h)` and `find_library(fftw3f)`. `sudo apt install libfftw3-dev`, `conda install -c conda-forge fftw`, or `-DCMAKE_PREFIX_PATH=<prefix>`. In the Intel build MKL supplies it and FFTW3 is not linked |

If NLopt or FFTW3 came from conda rather than the system, the programs need `LD_LIBRARY_PATH` set to
that environment's `lib` at run time.

## Build options

| Option | Default | Effect |
|---|---|---|
| `ADP_INTEL` | `OFF` | Build with Intel oneAPI `icpx` and MKL. The executables lose the `_gcc` suffix, `voltool` is not built, and FFTW3 is taken from MKL instead of being linked. |
| `ADP_USE_ENV_FLAGS` | `OFF` | Keep `CXXFLAGS`/`CFLAGS`/`CPPFLAGS`/`LDFLAGS` from the environment. By default they are cleared before `project()`, so an active conda environment cannot change the build flags and the numbers with them. |
| `ADP_BIN_DIR` | `bin/` of the repository | Directory receiving the executables. The default is tracked and holds the binaries this repository ships; point it elsewhere to leave them untouched. |
| `ADP_CHACONLIB_TAG` | `f76789b` | chaconlib commit to build against. |

`CMAKE_BUILD_TYPE` defaults to `Release` and can be left alone: the optimisation flags of every target
are stated explicitly in `CMakeLists.txt`, and `CMAKE_CXX_FLAGS_<CONFIG>` are emptied so CMake adds no
`-DNDEBUG`. No target is built with `-U_FORTIFY_SOURCE`; the old build carried it to hide a `libpdb`
overflow that chaconlib fixes in the source. The programs link dynamically, where the old GCC link line
said `-static`.

## Other flavors

Intel oneAPI. Source `setvars.sh` first, so `icpx` and MKL are on the path. The conda MKL ships no
`fftw3.h`, so `CMAKE_PREFIX_PATH` must also hold a prefix with that one header:

```bash
cmake -S . -B build-intel -DADP_INTEL=ON -DCMAKE_PREFIX_PATH=<prefix with nlopt and fftw3.h>
cmake --build build-intel -j          # -> bin/adpem, bin/adpem_opt, bin/pdb2vol, bin/rmsd, bin/pdb
```

## Tests

```bash
ctest --test-dir build
```

or run the golden harness directly:

```bash
tests/golden/check.sh -b bin
```

It simulates maps with `pdb2vol` from the 1MLC receptor and ligand in `tests/golden/data/`, runs 65
cases of `adpem` and `adpem_opt` over them with the clock pinned by an `LD_PRELOAD` stub, and
compares the sha256 of every file each case writes plus its normalised transcript against
`tests/golden/reference/hashes.txt`: 518 hashes. Each compiler has its own reference
(`reference/hashes_intel.txt`, also 518), because the last digits differ between toolchains. Exit
status is 0 only when every hash matches. `tests/golden/README.md` says what is normalised, what is
covered and the lineage of each reference.

## Single fitting

For fitting a single atomic structure, a collection of atomic structures or an EM density map into an EM density map enter the following command at the prompt:
<div class="box-content">adp_em &lt;em map&gt; &lt;pdb/map/list&gt; &lt;bw&gt; &lt;cutoff&gt; &lt;resolution/cutoff&gt;</div>
<p>where:</p>
<table style="width: 620px; height: 485px;" border="2"><colgroup> <col width="70" /> <col width="472" /> </colgroup>
<tbody>
<tr>
<td bgcolor="#f0f0f0" width="70">
<p>em map</p>
</td>
<td width="472">
<p>Filename of the fitting 3D frame.</p>
<p>3D electron microscopy experimental map. Situs and CCP4 formats are only accepted with extensions ".sit" and ".cpp4". Be careful with the byte-order/architecture.</p>
</td>
</tr>
<tr>
<td bgcolor="#f0f0f0" width="70">
<p>pdb/map/list</p>
</td>
<td width="472">
<p>Filename be fitted. Depending on the extension:</p>
<ul style="list-style-type: circle;">
<li>To fit a single atomic structure a file with extension ".pdb" or ".mol" is expected.</li>
<li>To fit a 3D electron map use files with extension ".ccp4" or ".sit".</li>
<li>If multiple option is set (-m) then a text file with a list of PDB filenames is expected</li>
</ul>
</td>
</tr>
<tr>
<td bgcolor="#f0f0f0" width="70">
<p>bw</p>
</td>
<td width="472">
<p>Bandwidth used in the harmonic transformation. It must be an even number. The default value is 16. Higher values can be used (e.g. 24 or 32) for docking cases where additional rotational accuracy is needed or for large structures. Remember that the computational cost increases with this parameter.</p>
</td>
</tr>
<tr>
<td bgcolor="#f0f0f0" width="70">
<p>Cutoff</p>
</td>
<td width="472">
<p>Density threshold value for the experimental map. All density levels below this value will be discarted.</p>
</td>
</tr>
<tr>
<td bgcolor="#f0f0f0" width="70">
<p>resolution/cutoff</p>
</td>
<td width="472">
<p>Depending on the type of element to fit:</p>
<ul style="list-style-type: circle;">
<li>If a Pdb file/s are fitted: Nominal resolution of the projection map in Å. Our resolution criterion follows EMAN critera (e.g. PDB2MRC tool)</li>
<li>If a 3d map is fitted: Density threshold value for the fitted map</li>
</ul>
</td>
</tr>
</tbody>
</table>
<p> </p>

## Multiple fitting

For fitting multiple atomic structures into an EM density map use:
<div class="box-content">&gt;adp_em &lt;EM map&gt; &lt;pdb&gt; &lt;bw&gt; &lt;cutoff&gt; &lt;resolution&gt; -m</div>
<p>Exactly the same parameters as before with the exception of:</p>
<table style="width: 550px;" border="2"><colgroup> <col width="54" /> <col width="488" /> </colgroup>
<tbody>
<tr>
<td bgcolor="#f0f0f0" width="54">
<p>-m</p>
</td>
<td width="488">
<p>This option tells the program that multiple atomic structures will be provided</p>
</td>
</tr>
</tbody>
</table>

## Advanced options

Many optional parameters can be used for tuning up the docking tool. The more useful are:</p>
<table style="width: 550px;" border="2"><colgroup> <col width="54" /> <col width="488" /> </colgroup>
<tbody>
<tr>
<td bgcolor="#f0f0f0" width="54">
<p>−h</p>
</td>
<td width="488">
<p>Displays usage information and exits</p>
</td>
</tr>
<tr>
<td bgcolor="#f0f0f0" width="54">
<p>−f &lt;int&gt;</p>
</td>
<td width="488">
<p>This option sets the fitting criterion used:</p>
<ul>
<li>
<p><i>0 </i>Standard linear cross-correlation. The scalar product between the density maps of the low resolution map and the low-pass filtered atomic structure. Recommended for resolutions &lt; 15Å and when the atomic model accounts for all the density of the map. Used when <code>-f</code> is not given and the fifth argument is better than 14Å.</p>
</li>
<li>
<p><i>1 </i>A Laplacian filter is applied to maximize the fitting contrast. Recommended for resolutions &gt; 15Å and when the atomic model only accounts for a part of the density of the experimental map. Used when <code>-f</code> is not given and the fifth argument is 14Å or worse. No other value is accepted: <code>-f 2</code> was never implemented and is rejected at parse time.</p>
</li>
</ul>
</td>
</tr>
<tr>
<td bgcolor="#f0f0f0" width="54">
<p>−n &lt;int&gt;</p>
</td>
<td width="488">
<p>Number of saved solutions (default 20)</p>
</td>
</tr>
<tr>
<td bgcolor="#f0f0f0" width="54">
<p>−t &lt;float&gt;</p>
</td>
<td width="488">
<p>Translational sampling in Å (default twice of voxel size). Values &gt;6Å should be not used.</p>
</td>
</tr>
<tr>
<td bgcolor="#f0f0f0" width="54">
<p>−s &lt;int&gt;</p>
</td>
<td width="488">
<p>Translational scan strategy:</p>
<ul>
<li>
<p><i>0 </i>Full search. All the translational points inside the target EM map will be explored.</p>
</li>
<li>
<p><i>1 </i>Limited. Radial search starting from the center of mass</p>
</li>
<li>
<p><i>2 </i>[default] Masking search.</p>
</li>
<li>
<p><i>3 </i>FFT masking search. Modes 0 and 3 are the ones that go through the FFT.</p>
</li>
<li>
<p><i>4 </i>Full search.</p>
</li>
</ul>
</td>
</tr>
</tbody>
</table>
<p>The value used when <code>-s</code> is not given is 2, although the usage string the program prints
labels 3 as the default.</p>
<p><br />Other options for expert users:</p>
<table style="width: 550px; height: 422px;" border="2"><colgroup> <col width="123" /> <col width="419" /> </colgroup>
<tbody>
<tr>
<td bgcolor="#f0f0f0" width="123">
<p>−−ne &lt;int&gt;</p>
</td>
<td width="419">
<p>Number peaks explored per docking (-m) (default 30)</p>
</td>
</tr>
<tr>
<td bgcolor="#f0f0f0" width="123">
<p>−−np &lt;int&gt;</p>
</td>
<td width="419">
<p>Number peaks stored per rotational point (default 3)</p>
</td>
</tr>
<tr>
<td bgcolor="#f0f0f0" width="123">
<p>−−nr &lt;int&gt;</p>
</td>
<td width="419">
<p>Number peaks stored in the search (default 100)</p>
</td>
</tr>
<tr>
<td bgcolor="#f0f0f0" width="123">
<p>−−nrm &lt;int&gt;</p>
</td>
<td width="419">
<p>Number peaks stored in the multi-docking search (default 500)</p>
</td>
</tr>
<tr>
<td bgcolor="#f0f0f0" width="123">
<p>−−rt &lt;float&gt;</p>
</td>
<td width="419">
<p>Translational threshold to remove duplicates, as a factor of the voxel size (default 3.0)</p>
</td>
</tr>
<tr>
<td bgcolor="#f0f0f0" width="123">
<p>−−rc &lt;float&gt;</p>
</td>
<td width="419">
<p>Rotational threshold to remove duplicates, as a factor of 180/bw degrees (default 2.0)</p>
</td>
</tr>
<tr>
<td bgcolor="#f0f0f0" width="123">
<p>−−lw &lt;float&gt;</p>
</td>
<td width="419">
<p>Width between spherical layers (default 1.0)</p>
</td>
</tr>
<tr>
<td bgcolor="#f0f0f0" width="123">
<p>−−cutoff2 &lt;float&gt;</p>
</td>
<td width="419">
<p>Density cutoff of the simulated map (default 0.0)</p>
</td>
</tr>
<tr>
<td bgcolor="#f0f0f0" width="123">
<p>-R</p>
</td>
<td width="419">
<p>Reference PDB to compute rmsd</p>
</td>
</tr>
<tr>
<td bgcolor="#f0f0f0" width="123">
<p>--off</p>
</td>
<td width="419">
<p>Disable the off-lattice refinement of the solutions</p>
</td>
</tr>
</tbody>
</table>
<p>The tables above list the useful subset. <code>-h</code> prints the whole set, which also covers
<code>-b</code> (only the backbone N, CA, C, O, CB atoms), <code>--fast</code> (interpolate the maps
according to the resolution), <code>--no_save</code>, <code>-C</code> (UCSF Chimera output),
<code>-o</code> (output basename, default <code>adpEM</code>) and the precomputed tables
<code>-W</code>, <code>-D</code> and <code>-T</code>.</p>



