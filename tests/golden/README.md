# Golden output check for ADP_EM

```bash
tests/golden/check.sh -b <dir with adpem_gcc, adpem_opt_gcc and pdb2vol_gcc>
```

The programs must find `libnlopt` and `libfftw3f` (`LD_LIBRARY_PATH` if they are not installed
system-wide). The run takes a few seconds and works in a temporary directory; `-o DIR` keeps it.

There is one reference per compiler, because the last digits differ. Both were recorded on
2026-12-23 with the sources as they came from the sbg tree, before any code moved to chaconlib, and
the flags of `CMakeLists.txt`. `check.sh` picks one by the name of the programs:

- `reference/hashes.txt` (`adpem_gcc`): g++ 13.
- `reference/hashes_intel.txt` (`adpem`): icpx 2026.2.1, MKL 2026.2.2. Those sources needed two
  changes: explicit casts from `void *`, which icpx requires, and no call to destroy an FFTW plan that
  was never created, which crashes with MKL (`-s 0`, `-s 3`). The result is the same with one or
  several MKL threads. MKL and the Intel math library choose their code by processor, so another
  machine may need its own reference.

Both were extended later that day, when the crashes of `-m` and `-R` were fixed: the cases that crashed
were added and the statistics of `adpem_opt`, then masked, are now compared. The other 360 hashes did
not change.

On 2026-12-30 the hashes of 17 `.mrc` files were renewed in both: a map whose origin is off the grid now
has its three start indices at zero in the header (bytes 20 to 27). The rest of those files is the same.

Lineage of `reference/hashes_intel.txt`: it was regenerated on 2026-12-30 because three cases changed
with deliberate bug fixes of that day: `filter2` (`-f 2` is now rejected), and `opt_fix_cc` and
`opt_fix_lap` (the last atom of each `--fixed` structure is now projected). Evidence that nothing else
moved: the Intel build just before those fixes matched the previous reference in 522 of 522 files, and
the head built against the older chaconlib (its review fixes of 2026-12-30) gives the same three
differences, so chaconlib is not involved.

Input: the 1MLC receptor (`rec.pdb`) and ligand (`lig.pdb`) of FRODOCK's test set and both together
(`full.pdb`). `pdb2vol` simulates the maps from them. Covered: the five translational searches of
`adpem` with and without the Laplacian filter, bandwidth, `--off`, `--fast`, `-b`, `--noBFW`,
`--cutoff2`, `-C`, `--no_save`, thresholds and list sizes, `-f 2`, map-in-map fitting, resampled maps
several structures (`-m`) in every search mode, with and without refinement and in both orders, the
RMSD to a reference (`-R`), and `adpem_opt` with one and two structures,
fixed structures and both filters.

- `faketime.c` pins `time()`: `-s 0` and `-s 3` seed their random rotations with it.
- Elapsed times and the progress bar are removed from the output.
- `-T` is covered only by its missing-file error: no original file is available (ISSUES.md).
- 2027-01-02: `opt_help/out.txt` re-recorded in `hashes.txt` (GCC) only. `adpem_opt` moved from
  plain TCLAP to `chacon::CmdLine` (TCLAP 1.6): its `--help` now names the program `adpem_opt`
  instead of the path it was run from, lists the required arguments first and has `-v`. The other
  521 outputs are unchanged. `hashes_intel.txt` still holds the old help text: re-record that row
  on the next Intel run.
