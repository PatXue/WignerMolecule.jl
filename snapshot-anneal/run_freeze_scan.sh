#!/usr/bin/env bash
# Freezing-temperature scan for the zigzag.pdf replica and the VBS replica at βμ = -32.37,
# both in parallel (4 threads each), then plot every final configuration.
#   ./run_freeze_scan.sh                  (5.0–10.0 K ladder, then 3 refinement rounds)
#   N_SWEEPS=20000 ./run_freeze_scan.sh   (longer timescale)
set -uo pipefail
cd "$(dirname "$0")"
trap 'afplay /System/Library/Sounds/Glass.aiff 2>/dev/null' EXIT
DATA="$PWD/../../WignerMoleculeData/dimer-jobs"
export OUT="${OUT:-$PWD/out_freeze}"
mkdir -p "$OUT"
NT="${THREADS_EACH:-4}"
BM=-32.36842105263158
LADDER="${LADDER:-5,5.5,6,6.5,7,7.5,8,8.5,9,9.5,10}"

julia --startup-file=no -t "$NT" freeze_scan.jl zigzag "$DATA/afm-fe-zigzag.data/task0001" 4 "$BM" zigzag_scan "$LADDER" 2>&1 | tee "$OUT/zigzag_scan.stdout" &
p1=$!
julia --startup-file=no -t "$NT" freeze_scan.jl vbs "$DATA/vbs.data/task0002" 1 "$BM" vbs_scan "$LADDER" > "$OUT/vbs_scan.stdout" 2>&1 &
p2=$!
fail=0
wait $p1 || fail=1
wait $p2 || fail=1
echo; cat "$OUT/vbs_scan.stdout"
(( fail )) && { echo "a scan FAILED"; exit 1; }
julia --startup-file=no plot_snapshots.jl "$OUT"/zigzag_scan.h5 "$OUT"/vbs_scan.h5
echo "done: $OUT/{zigzag,vbs}_scan.csv, configurations plotted in $OUT/plots/"
