#!/usr/bin/env bash
# Batch 1: vbs + zigzag at (βμ = -15, T = 10 K), in parallel.
# Batch 2 (after batch 1 finishes): vbs + zigzag at (0, 10 K) and (-20, 2.5 K), 4 in parallel.
# Then plot everything.
#   ./run_all.sh          full runs  (outputs in ./out)
#   ./run_all.sh smoke    tiny L=12 test of the whole pipeline (outputs in ./out_smoke)
set -uo pipefail
cd "$(dirname "$0")"

if [[ "${1:-}" == "smoke" ]]; then
    export SMOKE=1 OUT="$PWD/out_smoke"
else
    export OUT="$PWD/out"
fi
mkdir -p "$OUT"
JL=(julia --startup-file=no)

echo "== instantiating / precompiling environments (first time can take several minutes)"
"${JL[@]}" -e 'import Pkg; Pkg.activate(".."); Pkg.instantiate(); using WignerMolecule' || exit 1

run_batch() {                     # args: groups of "phase betamu T_K label seed"
    local pids=() labels=()
    while (( $# )); do
        read -r ph bm tk lab sd <<< "$1"; shift
        echo "   starting $lab   (log: $OUT/$lab.stdout)"
        "${JL[@]}" anneal.jl "$ph" "$bm" "$tk" "$lab" "$sd" > "$OUT/$lab.stdout" 2>&1 &
        pids+=($!); labels+=("$lab")
    done
    local fail=0
    for k in "${!pids[@]}"; do
        if wait "${pids[$k]}"; then echo "   finished ${labels[$k]}"
        else echo "   FAILED ${labels[$k]} -- see $OUT/${labels[$k]}.stdout"; fail=1; fi
    done
    return $fail
}

echo "== batch 1: βμ = -15, T = 10 K"
run_batch "vbs -15 10 vbs_bm-15_T10K 11" \
          "zigzag -15 10 zigzag_bm-15_T10K 12" || exit 1

echo "== batch 2: βμ = 0, T = 10 K and βμ = -20, T = 2.5 K"
run_batch "vbs 0 10 vbs_bm0_T10K 21" \
          "zigzag 0 10 zigzag_bm0_T10K 22" \
          "vbs -20 2.5 vbs_bm-20_T2.5K 23" \
          "zigzag -20 2.5 zigzag_bm-20_T2.5K 24" || exit 1

echo "== plotting"
"${JL[@]}" -e 'import Pkg; Pkg.activate("../analysis"); Pkg.instantiate()' || exit 1
"${JL[@]}" plot_snapshots.jl "$OUT"/*.h5
echo "== done. Snapshots: $OUT/*.h5, plots: $OUT/plots/"
