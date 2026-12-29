#!/usr/bin/env bash
# Rebuild privately from the existing local Git object store, sealed ZIP and cell cache.
set -euo pipefail
umask 077
src="$(cd "$(dirname "$0")" && pwd)"
mode=${1:---full}
case "$mode" in --setup|--tables|--full) ;; *) echo 'Use --setup, --tables, or --full' >&2 ;exit 2;; esac
export TZ=Australia/Perth PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export R="${R:-/workspace/project-r05}" Z="${Z:-/workspace/Codex-R05-Stage17-sealed.zip}"
export T=c5fe463f91e6d0a31a907a1cdf138bf061328b73 V=fc843c5cd0cf3b10f101196a91744f1b008fcec2 U=6823085bdf3bfd39706551ad0fc30fde175c77d6
export NE=df00b5f33558abde17ced0066f5f742801c16350 J=e41cb9a89a201821675970f3e52e1052709a15ec
export CACHE12="${CACHE12:-/workspace/r12-tmp/cells}" CACHE15="${CACHE15:-/workspace/r15-tmp/cells}"
D="$(mktemp -d "${TMPDIR:-/tmp}/r05-17-audit.XXXXXXXX")"
export D Q="$D/review" L="$D/work" S="$D/snapshot" F="$D/snapshot/round-05"
export C="$F/stage-17/codex" N="$F/stage-17/neon" H="$F/stage-17/shared" B="$F/stage-16" EP12="$F/stage-12/shared" EP15="$F/stage-15/shared" MPLCONFIGDIR="$L/mpl" XDG_CACHE_HOME="$L/cache"
printf 'Private workspace %s\n' "$D"
mkdir -p "$Q/figures" "$L" "$S"
cp "$src"/*.py "$src"/*.sh "$src"/review.??.md "$Q/"
cd "$Q"
bash restore.sh > restore.log
bash prepare.sh > prepare.log
python integrity.py > integrity.log
if [[ "$mode" == --setup ]]; then echo 'Setup and input checks passed'; exit 0; fi
for f in spot a readout factorial b2 vectors reference compare conventions; do
  printf 'Running %s\n' "$f"
  python "$f.py" > "$f.log"
done
if [[ "$mode" == --full ]];then
    python replay_a.py > A_replays.log
    python plots.py
    python offline.py
    python verify.py
fi
for f in A_windows.csv controls.csv source_ratios.csv contrasts.csv clocks.csv quality.csv response.csv kepler.csv persist3_alignment.csv turns.csv;do
  if ! cmp -s "$src/$f" "$f";then printf 'Byte difference in %s — inspect numeric tolerances and environment\n' "$f";fi
done
