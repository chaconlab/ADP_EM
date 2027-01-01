#!/usr/bin/env bash
#
# Golden-output check for ADP_EM. Runs every case below and compares the hash of
# every file it writes, and of its normalised output, with the reference of the
# compiler: reference/hashes.txt (gcc) or reference/hashes_intel.txt (icpx).
#
#   tests/golden/check.sh                    # bin/, compare
#   tests/golden/check.sh -b /path/to/bin    # another build directory
#   tests/golden/check.sh -o DIR             # keep the run directories in DIR
#   tests/golden/check.sh --update           # rewrite the reference
#
# The bin directory must hold adpem, adpem_opt and pdb2vol (with or without the
# _gcc suffix). See README.md for what is normalised and why.
set -uo pipefail
G=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BIN="$G/../../bin"; WORK=""; UPDATE=0
while [ $# -gt 0 ]; do
  case "$1" in
    -b) BIN=$2; shift 2 ;;
    -o) WORK=$2; shift 2 ;;
    --update) UPDATE=1; shift ;;
    *) sed -n '3,13p' "$0"; exit 2 ;;
  esac
done
BIN=$(cd "$BIN" && pwd) || exit 2
if   [ -x "$BIN/adpem_gcc" ]; then X=_gcc; REF="$G/reference/hashes.txt"
elif [ -x "$BIN/adpem" ];     then X=;     REF="$G/reference/hashes_intel.txt"
else echo "no adpem in $BIN" >&2; exit 2; fi
for t in adpem adpem_opt pdb2vol; do
  [ -x "$BIN/$t$X" ] || { echo "missing $BIN/$t$X" >&2; exit 2; }
done
KEEP=1; [ -n "$WORK" ] || { WORK=$(mktemp -d); KEEP=0; }
mkdir -p "$WORK/run"; WORK=$(cd "$WORK" && pwd)
export LC_ALL=C
cc -O2 -fPIC -shared -o "$WORK/faketime.so" "$G/faketime.c" || exit 2

# Input maps, simulated from the structures (hashed too: they check pdb2vol).
mkdir -p "$WORK/run/maps"; cd "$WORK/run/maps" || exit 2
cp "$G"/data/*.pdb .
{ "$BIN/pdb2vol$X" full.pdb full10.mrc 10 3
  "$BIN/pdb2vol$X" full.pdb full18.sit 18 4 --noBFW
  "$BIN/pdb2vol$X" lig.pdb lig10.mrc 10 3
  "$BIN/pdb2vol$X" lig.pdb lig10f.mrc 10 3 -f 1; } > out.txt 2>&1
# starting poses for adpem_opt: each structure moved off its place in the map
move() { awk -v x="$2" -v y="$3" -v z="$4" '/^ATOM/{printf "%s%8.3f%8.3f%8.3f%s\n",
  substr($0,1,30),substr($0,31,8)+x,substr($0,39,8)+y,substr($0,47,8)+z,substr($0,55)}' "$1.pdb" > "$1_moved.pdb"; }
move lig 1.2 -0.8 0.9; move rec -0.7 1.1 0.6

normalise() {
  # progress bar redraws and elapsed times
  tr '\r' '\n' < "$1" | sed -E \
    -e '/^adpem> +\[/d' \
    -e 's/(time:?|Time) +[0-9.]+ [a-z]+/\1 T/' \
    -e 's/^(adpem> +[0-9.]+ +[0-9]+ +-?[0-9.e+]+) +[0-9.]+ sec *$/\1 T/'
}

run() {   # run <case> <program> <args...>
  local c=$1 p=$2; shift 2
  ( mkdir -p "$WORK/run/$c"; cd "$WORK/run/$c" || exit 1
    cp "$WORK"/run/maps/*.{pdb,mrc,sit} .
    printf 'lig.pdb\nrec.pdb\n' > list.txt
    printf 'rec.pdb\nlig.pdb\n' > list_rev.txt
    PATH="$BIN:$PATH" LD_PRELOAD="$WORK/faketime.so" "$p$X" "$@" > raw.txt 2>&1
    echo "exit $?" >> raw.txt
    normalise raw.txt > out.txt; rm raw.txt
    for f in "$WORK"/run/maps/*.{pdb,mrc,sit}; do rm -f "$(basename "$f")"; done ) &
  while [ "$(jobs -rp | wc -l)" -ge 8 ]; do wait -n; done
}

# adpem: the five translational searches, with and without the Laplacian filter
for s in 0 1 2 3 4; do
  run "s${s}_cc"  adpem full10.mrc lig.pdb 8 0.01 10 -n 4 -s $s -f 0
  run "s${s}_lap" adpem full10.mrc lig.pdb 8 0.01 10 -n 4 -s $s -f 1
done
run bw16      adpem full10.mrc lig.pdb 16 0.01 10 -n 10
run lowres    adpem full18.sit rec.pdb 8 0.01 18 -n 5
run off       adpem full10.mrc lig.pdb 8 0.01 10 -n 4 --off
run fast      adpem full10.mrc lig.pdb 8 0.01 20 -n 4 --fast
run backbone  adpem full10.mrc lig.pdb 8 0.01 10 -n 4 -b
run nobfw     adpem full10.mrc lig.pdb 8 0.01 10 -n 4 --noBFW
run cutoff2   adpem full10.mrc lig.pdb 8 0.01 10 -n 4 --cutoff2 0.05
run chimera   adpem full10.mrc lig.pdb 8 0.01 10 -n 4 -C
run multi     adpem full10.mrc list.txt 8 0.01 10 -n 6 -m --off
run multi_lap adpem full18.sit list.txt 8 0.01 18 -n 6 -m --off --nrm 40
# a second map, several structures and a resampled map in every search mode
for s in 0 1 2 3 4; do
  run "map_s$s"  adpem full10.mrc lig10.mrc 8 0.01 0.01 -n 3 -s $s
  run "fast_s$s" adpem full18.sit rec.pdb 8 0.01 18 -n 5 -s $s --fast -t 1.5
done
for s in 0 1 2 3 4; do run "multi_s$s" adpem full10.mrc list.txt 8 0.01 10 -n 6 -m --off -s $s --nrm 40; done
run map_lap   adpem full10.mrc lig10f.mrc 8 0.01 0.01 -n 3 -f 1 -s 3 --cutoff2 0.02
run map_units adpem full18.sit lig10.mrc 8 0.01 0.01 -n 3
run map_big   adpem full10.mrc full18.sit 8 0.01 0.01 -n 3 -s 1
run multi_b   adpem full10.mrc list.txt 8 0.01 10 -n 6 -m -b --off --nrm 40
run multi_ns  adpem full10.mrc list.txt 8 0.01 10 -n 6 -m --off --nrm 40 --no_save
# several structures with refinement, in both orders: the results must not depend on it
run multi_ref     adpem full10.mrc list.txt 8 0.01 10 -n 6 -m --nrm 40
run multi_ref_rev adpem full10.mrc list_rev.txt 8 0.01 10 -n 6 -m --nrm 40
run multi_ref_b   adpem full10.mrc list.txt 8 0.01 10 -n 6 -m -b --nrm 40
run multi_ref_lap adpem full18.sit list.txt 8 0.01 18 -n 6 -m -f 1 --nrm 40
run multi_fast     adpem full10.mrc list.txt 8 0.01 20 -n 6 -m --fast --nrm 40
run multi_fast_rev adpem full10.mrc list_rev.txt 8 0.01 20 -n 6 -m --fast --nrm 40
run multi_short   adpem full10.mrc list.txt 8 0.01 10 -n 6 -m --off --nrm 8
# RMSD to a reference
run ref           adpem full10.mrc lig.pdb 8 0.01 10 -n 4 -R lig.pdb
run ref_ns        adpem full10.mrc lig.pdb 8 0.01 10 -n 4 -R lig.pdb --no_save
run badtri        adpem full10.mrc lig.pdb 8 0.01 10 -T nofile
run no_save   adpem full10.mrc lig.pdb 8 0.01 10 -n 4 -C -f 1 --no_save -b --noBFW
run options   adpem full10.mrc lig.pdb 12 0.01 10 -n 60 --nr 50 --np 5 --rc 1 --rt 1 -o other --lw 1.5 --off
run filter2   adpem full10.mrc lig.pdb 8 0.01 10 -n 4 -f 2 --off
run nomask    adpem full10.mrc lig.pdb 8 0.9 10
run help      adpem --help
run badlist   adpem full10.mrc nofile.txt 8 0.01 10 -m
# adpem_opt: refinement of one and two bodies, with and without a fixed one
run opt_help  adpem_opt --help
O="full10.mrc 0.01 10"
run opt1_cc    adpem_opt $O lig_moved.pdb -f 0
run opt1_lap   adpem_opt $O lig_moved.pdb -f 1
run opt2_cc    adpem_opt $O lig_moved.pdb rec_moved.pdb -f 0 -a 0.001
run opt2_lap   adpem_opt $O lig_moved.pdb rec_moved.pdb -f 1 -a 0.001
run opt_fix_cc  adpem_opt $O lig_moved.pdb -f 0 --fixed rec.pdb,lig.pdb -r 5 -t 3
run opt_fix_lap adpem_opt $O lig_moved.pdb -f 1 --fixed rec.pdb --noBFW -o named
run opt_chimera adpem_opt $O lig_moved.pdb -C
wait

cd "$WORK/run" || exit 2
find . -type f | sort | xargs sha256sum | sed 's|  \./|  |' > "$WORK/hashes.txt"
if [ "$UPDATE" = 1 ]; then
  cp "$WORK/hashes.txt" "$REF"; echo "reference updated: $(wc -l < "$WORK/hashes.txt") files"; rc=0
elif diff "$REF" "$WORK/hashes.txt" > "$WORK/diff.txt"; then
  echo "PASS: $(wc -l < "$WORK/hashes.txt") files identical"; rc=0
else
  cat "$WORK/diff.txt"; echo "FAIL"; rc=1
fi
[ "$KEEP" = 1 ] || rm -rf "$WORK"
exit $rc
