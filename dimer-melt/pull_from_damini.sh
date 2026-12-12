#!/usr/bin/env bash
# Run on your Mac.  Copies damini's dimer-melt results into ./from_damini/
# (results.json, logs, analysis output; not the bulky .data checkpoint dirs),
# then runs the analysis locally.
#   ./pull_from_damini.sh              final results
#   ./pull_from_damini.sh merge        first merge whatever has run so far on damini
set -euo pipefail
HOST="${HOST:-rveitas@damini.phys.cmu.edu}"
REMOTE="${DEST:-wigner-melt}/WignerMolecule.jl/dimer-melt"
cd "$(dirname "$0")"
if [[ "${1:-}" == "merge" ]]; then
    # NPROC must match the running job's; read it from the shard logs it wrote
    ssh "$HOST" "cd $REMOTE && export PATH=\$HOME/.juliaup/bin:\$PATH && \
        NPROC=\$(ls out/log-s*.txt | wc -l) ./run_local.sh merge"
fi
mkdir -p from_damini
rsync -a --exclude '*.data' "$HOST:$REMOTE/out/" from_damini/
rsync -a "$HOST:$REMOTE/damini_run.log" from_damini/ 2>/dev/null || true
python3 analyze_melt.py from_damini
