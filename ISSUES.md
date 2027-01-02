# Known issues

Defects found during the refactor. The open ones are recorded, not fixed: fixing them would change
what the programs do. All of them are in the original sbg sources.

## opt-lcc-sign: sign of "Initial CC" with `-f 1`

With the Laplacian filter `adpem_opt` prints the initial correlation with its sign changed (the
value the optimiser minimises); without the filter it prints it with the right sign.

## opt-fixed-last-atom: the last atom of each fixed structure is left out

Fixed on 2026-12-30: the loop that projects the `--fixed` structures stopped at
`pdbAN-1` and now runs to `pdbAN` (`src/adpem_opt/main.cpp`). It is kept here because it was a
defect of the original sources, and because it changed the reference of the cases that use
`--fixed`.

## opt-ccopt: `CCOPT()` in `adpem_opt` is not used and cannot work

An experiment to fit the form factors, called only from commented-out lines. It read `d->pdb[i]`
with `i` uninitialised; `i` starts at 0 now (2027-01-02, to build without warnings), so it would
use the first structure only. It still is not used.

## Fixed in the refactor of `main()` (2026-12-23)

- The FFT searches of `adpem` destroyed a plan that was never created and never destroyed another
  one. It went unnoticed with gcc and FFTW; with MKL it is a segmentation fault.
- The error for a missing `-W` file printed an uninitialised name; it prints the name of the file.

## Fixed safe defects (2026-12-23)

Only runs that crashed, or figures printed from uninitialised memory, change.

- multi-refine: `adpem -m` deleted each structure before the refinement (on by default) and the FFT
  searches (`-s 0`, `-s 3`) copied it, a segmentation fault. It is now deleted at the end of its turn.
  Two states that the refinement left for the next structure are also reset: the average of the map
  and, with `--fast`, the resampled map. The results do not depend on the order of the list.
- ref-rmsd: `adpem -R` computed the RMSD with a deleted structure, a segmentation fault. With
  `--no_save` the structure is now moved too, so the RMSD is that of the solution.
- multi-log: `adpem_multi.log` has as many rows per structure as the list has, 10 at most. With
  `--nrm 8`, rows 9 and 10 held garbage.
- trig-header: `adpem -T` read its header into a buffer 8 bytes too small. A file that cannot be opened
  is now an error. There is no original `-T` file to test with. With one written for `--bw 8` from the
  indices the code reads, the solutions are those of the search without `-T`, up to 0.01 degrees.
- opt-stats: `adpem_opt` sets `average1`, `average2` and `dim_vol` before it uses them, so the "Final
  dimensions ... voxels", "EM map avg" and per-structure "avg ... sig ... CC" figures are now right.
