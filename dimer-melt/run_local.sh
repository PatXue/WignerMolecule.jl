#!/usr/bin/env bash
# (superseded by carlo_shards.sh, kept because the running damini job uses it)
# Run melt.jl on this machine: NPROC independent single-process Carlo jobs,
# each taking every NPROC-th task (no MPI needed).
#
#   ./run_local.sh smoke     L=12 pipeline test, ~2-5 min
#   ./run_local.sh           full run   (env QUICK=1 halves the sweeps)
#   NPROC=6 ./run_local.sh   override the number of parallel processes
#   POINTS="fm stripe" ./run_local.sh   skip the two control points
#
# Interrupted?  Re-run the same command (same NPROC): Carlo resumes from
# checkpoints.  Partial results:  ./run_local.sh merge
# Progress:  tail -f out/log-s*.txt     (or out_smoke/ for smoke)
set -uo pipefail
cd "$(dirname "$0")"

MODE="${1:-run}"
if [[ "$MODE" == "smoke" ]]; then export SMOKE=1; OUT=${OUTNAME:-out_smoke}; CMD=run
elif [[ "$MODE" == "merge" ]]; then OUT=${OUTNAME:-out}; CMD=merge
else OUT=${OUTNAME:-out}; CMD=run; fi
export OUTNAME=$OUT
mkdir -p "$OUT"

# Default: performance cores on Apple silicon, else physical cores.
if [[ -z "${NPROC:-}" ]]; then
    NPROC=$(sysctl -n hw.perflevel0.physicalcpu 2>/dev/null \
         || sysctl -n hw.physicalcpu 2>/dev/null || nproc)
fi
NTASK=$(julia --startup-file=no melt.jl count)
(( NPROC > NTASK )) && NPROC=$NTASK
export NSHARDS=$NPROC
JL=(julia --startup-file=no)

echo "== $NTASK tasks on $NPROC processes ($CMD)"
if [[ "$CMD" == run ]]; then
    echo "== instantiating / precompiling (once, before the parallel start)"
    "${JL[@]}" -e 'import Pkg; Pkg.activate(".."); Pkg.instantiate(); using WignerMolecule, Carlo' || exit 1
    # keep a laptop awake while the jobs run (macOS)
    [[ "$(uname)" == Darwin ]] && { caffeinate -is -w $$ & }
fi

pids=()
for ((i = 1; i <= NPROC; i++)); do
    SHARD=$i "${JL[@]}" melt.jl "$CMD" > "$OUT/log-s$i.txt" 2>&1 &
    pids+=($!)
done
fail=0
for i in "${!pids[@]}"; do
    wait "${pids[$i]}" || { echo "   shard $((i+1)) FAILED, see $OUT/log-s$((i+1)).txt"; fail=1; }
done
echo "== done ($CMD). Results: $OUT/melt-*.results.json"
echo "   Analyse: python3 analyze_melt.py $OUT"
exit $fail
