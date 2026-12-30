#!/usr/bin/env bash
set -euo pipefail
umask 077
source_dir=$(cd -- "$(dirname -- "$0")" && pwd)
export TZ=Australia/Perth PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export R="${REPOSITORY:-/workspace/project-r05}"
export Z="${CODEX_SEAL:-/workspace/Codex-R05-Stage18-sealed.zip}"
export CACHE12="${CACHE12:-/workspace/r12-tmp/cells}" CACHE15="${CACHE15:-/workspace/r15-tmp/cells}"
export F="$R/round-05"
export C0=d2b89f455de040eef9d59c812ead3780963e7af4 N0=ded786e42247c664877e8ead4b00a436070a200d T=5844abe496afefdc8a5181097fa76be8cee4bf7b V=03c5ec7dd45c99016064a73cfc2daa178d007b94 U=2f481cc22f20d3e4d8ebdc5b101f8b54afa7fd24
D=$(mktemp -d "${TMPDIR:-/tmp}/stage18-check.XXXXXXXX")
export D S="$D/snapshot" Q="$D/review" L="$D/work"
export A="$S/round-05/stage-18" P17="$F/stage-17" EP12="$F/stage-12/shared" EP15="$F/stage-15/shared" MPLCONFIGDIR="$L/mpl" XDG_CACHE_HOME="$L/cache"
export C="$A/codex" N="$A/neon" H="$A/shared"
echo "$D"
mkdir -p "$Q/figures" "$S" "$L"
cp "$source_dir"/*.sh "$source_dir"/*.py "$source_dir"/review.*.md "$Q/"
cd "$Q"
for action in restore prepare;do bash "$action.sh" >"$action.log" 2>&1;done
for action in integrity clocks18 responses observables kepler_check compare submitted display findings figures;do
    echo "$action"
    python "$action.py" >"$action.log" 2>&1
done
if [ "${1:-}" != "--tables-only" ];then
    python replay18.py >replay18.log 2>&1
else
    echo "Using the prior segment replay log only for the embedded report and its integrity check."
    cp "$source_dir/replays.csv" .
fi
python offline.py >offline.log 2>&1
python verify.py
for table in *.csv; do
    if [ "${1:-}" = "--tables-only" ] && [ "$table" = replays.csv ]; then continue; fi
    cmp "$table" "$source_dir/$table"
done
echo "All generated CSV files reproduced byte for byte."
