#!/usr/bin/env bash
# Continue the zigzag.pdf replica (3.83 K) and the matching VBS replica (3.90 K)
# at T = 5 K, βμ = -32.37, both in parallel, then plot.
#   ./run_5K.sh            (N_TOTAL=100000 by default; override e.g. N_TOTAL=200000 ./run_5K.sh)
set -uo pipefail
cd "$(dirname "$0")"

# play the Glass sound when the script ends (success or failure)
trap 'afplay /System/Library/Sounds/Glass.aiff 2>/dev/null' EXIT
DATA="$PWD/../../WignerMoleculeData/dimer-jobs"
export OUT="${OUT:-$PWD/out_continue}"
mkdir -p "$OUT"
JL=(julia --startup-file=no)
BM=-32.36842105263158          # zigzag.pdf's βμ; the VBS replica starts at -31.84

"${JL[@]}" continue_from_dump.jl zigzag "$DATA/afm-fe-zigzag.data/task0001" 4 5 "$BM" zigzag_5K "${SEED_ZZ:-31}" > "$OUT/zigzag_5K.stdout" 2>&1 &
p1=$!
"${JL[@]}" continue_from_dump.jl vbs "$DATA/vbs.data/task0002" 1 5 "$BM" vbs_5K "${SEED_VBS:-32}" > "$OUT/vbs_5K.stdout" 2>&1 &
p2=$!
echo "running zigzag_5K (pid $p1) and vbs_5K (pid $p2); progress: tail -f $OUT/*.stdout"
fail=0
wait $p1 || { echo "zigzag_5K FAILED, see $OUT/zigzag_5K.stdout"; fail=1; }
wait $p2 || { echo "vbs_5K FAILED, see $OUT/vbs_5K.stdout"; fail=1; }
(( fail )) && exit 1
"${JL[@]}" plot_snapshots.jl "$OUT"/zigzag_5K.h5 "$OUT"/vbs_5K.h5
echo "done: $OUT/*.h5, plots in $OUT/plots/"
