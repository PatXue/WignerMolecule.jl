#!/usr/bin/env bash
# Runs on damini (plain Linux box, no scheduler).
#  1. makes sure the Julia version from Manifest.toml is available (juliaup in ~)
#  2. instantiates the environment (first time: ~10-20 min, plotting deps included)
#  3. smoke test (L=12); stops if it fails
#  4. full run with NPROC parallel processes (default: min(cores, 134))
# Launch detached (survives logout):
#   setsid nohup ./damini_run.sh > damini_run.log 2>&1 < /dev/null &
# Env passes through to run_local.sh: NPROC, QUICK=1, POINTS="fm stripe", LS="48 72"
set -uo pipefail
cd "$(dirname "$0")"
echo "== $(date)  host $(hostname), $(nproc) cores, load: $(cut -d' ' -f1-3 /proc/loadavg)"

JV=$(sed -n 's/^julia_version = "\(.*\)"/\1/p' ../Manifest.toml)
export PATH="$HOME/.juliaup/bin:$PATH"
if ! command -v juliaup >/dev/null; then
    echo "== installing juliaup into ~/.juliaup"
    curl -fsSL https://install.julialang.org | sh -s -- --yes || exit 1
fi
juliaup add "$JV" 2>/dev/null || true
juliaup default "$JV" || { echo "could not get Julia $JV"; exit 1; }
julia --version

# NPROC default: all cores, capped at the number of tasks.  On a shared box,
# set NPROC explicitly (check `uptime` / `top` for other users first).
export NPROC="${NPROC:-$(nproc)}"

echo "== smoke test $(date)"
NPROC=4 ./run_local.sh smoke || { echo "SMOKE TEST FAILED, see out_smoke/log-s*.txt"; exit 1; }
echo "== smoke ok, starting full run $(date)"
./run_local.sh
echo "== finished $(date)"
