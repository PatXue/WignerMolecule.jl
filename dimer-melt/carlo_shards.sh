#!/usr/bin/env bash
# carlo_shards.sh — run any Carlo job script as N independent single-process shards
# on one machine (no MPI, no Slurm).  Shard i of N takes tasks i, i+N, i+2N, ...
#
# usage:  ./carlo_shards.sh [options] JOB.jl [KEY=VAL ...]
#
#   JOB.jl            job script following the contract below (melt.jl, ti_runs.jl, ...)
#   KEY=VAL           extra environment for the job, e.g.  ALG=Worm POINTS="fm stripe" LS=48
#
# options
#   -n, --nproc N     number of shards (default: physical/perf cores; capped at #tasks)
#   -o, --out DIR     output directory (default: out_<job> or out_<job>_smoke)
#   -s, --smoke       pass SMOKE=1 (tiny lattice, few sweeps) — run this first
#   -m, --merge       merge partial results from checkpoints instead of running
#   -b, --background  detach (setsid nohup): safe to close the ssh session;
#                     launcher output goes to DIR/launcher.log
#       --nice K      run shards under `nice -n K` (be polite on a shared box)
#       --status      show per-shard state for DIR (alive/finished/failed + last log line)
#       --stop        kill the shards recorded in DIR/pids (only those)
#       --count       print the number of tasks and exit
#       --dry-run     show what would run, start nothing
#   -h, --help
#
# examples
#   ./carlo_shards.sh -s -n 4 ti_runs.jl                       # smoke test
#   ./carlo_shards.sh -n 54 -b --nice 5 ti_runs.jl POINT=fm    # overnight, detached
#   ./carlo_shards.sh -n 54 -b melt.jl ALG=Worm POINTS="fm stripe" -o out_worm
#   ./carlo_shards.sh --status -o out_ti_fm
#   ./carlo_shards.sh -m -n 54 ti_runs.jl -o out_ti_fm         # partial results
#
# Interrupted?  Re-run the same command with the SAME -n: Carlo resumes from checkpoints.
#
# Job-script contract (melt.jl and ti_runs.jl follow it):
#   `julia JOB.jl count`  prints the total number of tasks;
#   reads SHARD, NSHARDS (1-based), OUTNAME (output dir) and SMOKE from the environment;
#   `julia JOB.jl run|merge` passes ARGS to Carlo's start(job, ARGS).
set -uo pipefail
cd "$(dirname "$0")"

die() { echo "carlo_shards: $*" >&2; exit 2; }
NPROC="${NPROC:-}"; OUT=""; MODE=run; BG=0; NICE=""; DRY=0; JOB=""; EXTRA=()
while (($#)); do
    case "$1" in
        -n|--nproc) NPROC="$2"; shift 2 ;;
        -o|--out) OUT="$2"; shift 2 ;;
        -s|--smoke) export SMOKE=1; shift ;;
        -m|--merge) MODE=merge; shift ;;
        -b|--background) BG=1; shift ;;
        --nice) NICE="$2"; shift 2 ;;
        --status) MODE=status; shift ;;
        --stop) MODE=stop; shift ;;
        --count) MODE=count; shift ;;
        --dry-run) DRY=1; shift ;;
        -h|--help) sed -n '2,/^set -uo/p' "$0" | sed '$d' | sed 's/^# \{0,1\}//'; exit 0 ;;
        *=*) EXTRA+=("$1"); shift ;;
        *.jl) JOB="$1"; shift ;;
        *) die "unknown argument '$1' (try -h)" ;;
    esac
done
for kv in ${EXTRA[@]+"${EXTRA[@]}"}; do export "$kv"; done

if [[ -z "$OUT" ]]; then
    [[ -n "$JOB" ]] || die "give JOB.jl or -o DIR"
    OUT="out_$(basename "$JOB" .jl)"; [[ "${SMOKE:-0}" == 1 ]] && OUT+="_smoke"
fi

# ---------- modes that only inspect DIR ----------
if [[ "$MODE" == status ]]; then
    [[ -d "$OUT" ]] || die "no directory $OUT"
    alive=0; done_=0; bad=0
    for log in "$OUT"/log-s*.txt; do
        [[ -e "$log" ]] || die "no shard logs in $OUT"
        i=${log##*log-s}; i=${i%.txt}
        pid=$(awk -v s="$i" '$1==s{print $2}' "$OUT/pids" 2>/dev/null)
        if [[ -n "$pid" ]] && kill -0 "$pid" 2>/dev/null; then st=running; ((alive++))
        elif grep -q "stopping due to completion" "$log"; then st=done; ((done_++))
        else st=STOPPED; ((bad++)); fi
        printf "s%-3s %-8s %s\n" "$i" "$st" "$(grep -v '^\s*$' "$log" | tail -n1 | cut -c1-90)"
    done
    echo "== $alive running, $done_ finished, $bad stopped/failed   ($(ls "$OUT"/*.results.json 2>/dev/null | wc -l) results files)"
    exit 0
fi
if [[ "$MODE" == stop ]]; then
    [[ -f "$OUT/pids" ]] || die "no $OUT/pids"
    awk '{print $2}' "$OUT/pids" | xargs -r kill 2>/dev/null
    echo "== sent SIGTERM to shards in $OUT/pids (checkpoints survive; re-run to resume)"; exit 0
fi

[[ -n "$JOB" ]] || die "no JOB.jl given (try -h)"
[[ -f "$JOB" ]] || die "no such job script $JOB"
JL=(julia --startup-file=no)
NTASK=$("${JL[@]}" "$JOB" count) || die "'$JOB count' failed"
[[ "$MODE" == count ]] && { echo "$NTASK"; exit 0; }

if [[ -z "$NPROC" ]]; then
    NPROC=$(sysctl -n hw.perflevel0.physicalcpu 2>/dev/null \
         || sysctl -n hw.physicalcpu 2>/dev/null \
         || lscpu -p=core 2>/dev/null | grep -v '^#' | sort -u | wc -l)
    ((NPROC > 0)) || NPROC=$(nproc)
fi
((NPROC > NTASK)) && NPROC=$NTASK
export NSHARDS=$NPROC OUTNAME=$OUT
PRE=(); [[ -n "$NICE" ]] && PRE=(nice -n "$NICE")

echo "== $JOB: $NTASK tasks on $NPROC shards ($MODE) -> $OUT/"
((${#EXTRA[@]})) && echo "   env: ${EXTRA[*]}"
[[ "${SMOKE:-0}" == 1 ]] && echo "   SMOKE=1"
((DRY)) && { echo "   (dry run: nothing started)"; exit 0; }

if ((BG)); then          # re-launch ourselves detached, without -b
    mkdir -p "$OUT"
    args=(-n "$NPROC" -o "$OUT"); [[ "$MODE" == merge ]] && args+=(-m)
    [[ -n "$NICE" ]] && args+=(--nice "$NICE")
    setsid nohup "$0" "${args[@]}" "$JOB" ${EXTRA[@]+"${EXTRA[@]}"} \
        > "$OUT/launcher.log" 2>&1 < /dev/null &
    echo "== detached (launcher pid $!).  Watch: tail -f $OUT/launcher.log"
    echo "   Status: ./carlo_shards.sh --status -o $OUT"
    exit 0
fi

mkdir -p "$OUT"
if [[ "$MODE" == run ]]; then
    echo "== instantiating / precompiling (once, before the parallel start)"
    "${JL[@]}" -e 'import Pkg; Pkg.activate(".."); Pkg.instantiate(); using WignerMolecule, Carlo' || exit 1
    [[ "$(uname)" == Darwin ]] && { caffeinate -is -w $$ & }   # keep a Mac awake
fi

: > "$OUT/pids"
pids=()
for ((i = 1; i <= NPROC; i++)); do
    SHARD=$i ${PRE[@]+"${PRE[@]}"} "${JL[@]}" "$JOB" "$MODE" > "$OUT/log-s$i.txt" 2>&1 &
    pids+=($!); echo "$i $!" >> "$OUT/pids"
done
echo "== started $(date '+%F %T')"
fail=0
for i in "${!pids[@]}"; do
    wait "${pids[$i]}" || { echo "   shard $((i+1)) FAILED, see $OUT/log-s$((i+1)).txt"; fail=1; }
done
echo "== finished $(date '+%F %T') ($MODE). Results: $OUT/*.results.json"
exit $fail
