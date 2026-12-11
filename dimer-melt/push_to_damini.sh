#!/usr/bin/env bash
# Run on your Mac.  Copies the minimum needed for dimer-melt to damini:
#   ~/wigner-melt/WignerMolecule.jl/{Project,Manifest}.toml, src/,
#     analysis/ + high-temp/ Project.toml (workspace members), dimer-jobs/all_params.jld2,
#     dimer-melt/*.jl *.sh *.py
#   ~/wigner-melt/CarloAnalysis.jl/{Project.toml,src}   (path dep in the Manifest)
# No git history, no results, nothing deleted on either side.
#
#   ./push_to_damini.sh            copy only
#   ./push_to_damini.sh start      copy, then launch damini_run.sh detached
set -euo pipefail
HOST="${HOST:-rveitas@damini.phys.cmu.edu}"
DEST="${DEST:-wigner-melt}"                 # relative to the remote home
REPOS="$(cd "$(dirname "$0")/../.." && pwd)" # .../patrick_repos

# one ssh connection for all steps (one password/2FA prompt)
CTL="$HOME/.ssh/cm-dimer-melt-%r@%h:%p"
SSH=(ssh -o ControlMaster=auto -o ControlPath="$CTL" -o ControlPersist=60)
"${SSH[@]}" "$HOST" "mkdir -p $DEST"

cd "$REPOS"
FILES=(
  WignerMolecule.jl/Project.toml
  WignerMolecule.jl/Manifest.toml
  WignerMolecule.jl/src
  WignerMolecule.jl/analysis/Project.toml
  WignerMolecule.jl/high-temp/Project.toml
  WignerMolecule.jl/dimer-jobs/all_params.jld2
  WignerMolecule.jl/dimer-melt/melt.jl
  WignerMolecule.jl/dimer-melt/run_local.sh
  WignerMolecule.jl/dimer-melt/damini_run.sh
  WignerMolecule.jl/dimer-melt/analyze_melt.py
  WignerMolecule.jl/dimer-melt/worm_diag.jl
  WignerMolecule.jl/dimer-melt/ti_runs.jl
  WignerMolecule.jl/dimer-melt/carlo_shards.sh
  WignerMolecule.jl/dimer-melt/worm_exact_test.py
  WignerMolecule.jl/dimer-melt/slab.jl
  WignerMolecule.jl/dimer-melt/bmpt_scan.jl
  WignerMolecule.jl/dimer-melt/vbs_melt.jl
  WignerMolecule.jl/dimer-melt/vbs_ti.jl
  CarloAnalysis.jl/Project.toml
  CarloAnalysis.jl/src
)
rsync -aR --info=progress2 -e "${SSH[*]}" "${FILES[@]}" "$HOST:$DEST/" 2>/dev/null \
  || rsync -aR -e "${SSH[*]}" "${FILES[@]}" "$HOST:$DEST/"   # older macOS rsync
echo "== copied to $HOST:~/$DEST"

if [[ "${1:-}" == "start" ]]; then
  "${SSH[@]}" "$HOST" "cd $DEST/WignerMolecule.jl/dimer-melt && chmod +x *.sh && \
      setsid nohup ./damini_run.sh > damini_run.log 2>&1 < /dev/null & echo started, pid \$!"
  echo "== watch:  ssh $HOST 'tail -f ~/$DEST/WignerMolecule.jl/dimer-melt/damini_run.log'"
fi
