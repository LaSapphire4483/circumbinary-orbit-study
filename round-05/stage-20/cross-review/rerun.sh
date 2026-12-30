#!/usr/bin/env bash
# Private, pinned inputs only. No Git ref changes, uploads, or changes to archived files.
set -euo pipefail
umask 077
export R=${R:-/workspace/project-r05} Q=${Q:-/workspace/stage20-codex} S=${S:-/workspace/Codex-R05-Stage20-sealed.zip}
export CACHE12=${CACHE12:-/workspace/r12-tmp/cells} CACHE15=${CACHE15:-/workspace/r15-tmp/cells}
export TZ=Australia/Perth OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export N0=20bda5be606ae3d6e49eae189e39f145d35651c4 C0=66a2578ab4c81bacf635c6182f143abc0489fd5b T0=dc89ad10df0f026f3e9d4635275f762af1244f8a H0=d235ec8ec47542856ae71ce753ef48c3b36cb9e9 U0=03c5ec7dd45c99016064a73cfc2daa178d007b94
src=$(cd "$(dirname "$0")" && pwd)
D=$(mktemp -d "${TMPDIR:-/workspace}/recheck-s20-XXXXXXXX")
export D F="$R/round-05" U="$R/round-05/stage-19" V="$R/round-05/stage-18" B="$R/round-05/stage-19/codex" P="$Q/round-05/stage-20/codex"
export N="$D/snapshot/round-05/stage-20/neon" O="$D/review" W="$D/work"
export PYTHONPATH="$B" WORK19="$W" MPLCONFIGDIR="$W/mpl" XDG_CACHE_HOME="$W/cache"
echo "Fresh comparison directory $O"
mkdir -p "$W" "$O" "$N"
cp "$src"/*.py "$src"/*.js "$src"/*.sh "$src"/*.md "$O/"
cd "$O"
python3 verify_sources.py >sources.log
(cd "$P"; bash rerun.sh --verify; python3 check_inputs.py; cmp "$R/TASK-05-20.md" records/TASK-05-20.md; cmp "$R/TASK-05-20.en.md" records/TASK-05-20.en.md) >codex-integrity.log
(cd "$B"; bash audit.sh; bash build.sh; cd "$W"; python3 -u "$B/engine.py") >grids.log
bash build.sh
python3 field.py >field.log
python3 old_replay.py >old_replay.log
for script in corrections methods timing balance tables textaudit phase bounds sensitivity; do
    python3 "$script.py" >"$script.log"
done
python3 makefig.py >fig.log
python3 replay20.py >run20.log
python3 replay_roundtrip.py >roundtrip20.log
python3 consolidate.py >consolidate.log
python3 offline.py
node panel_test.js
python3 verify_review.py
