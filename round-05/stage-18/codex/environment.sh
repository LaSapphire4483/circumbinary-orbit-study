set -euo pipefail
: "${R:?Absolute released repository}" "${CACHE12:?Stage 12 cells}" "${CACHE15:?Stage 15 cells}"
export R CACHE12 CACHE15 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 TZ=Australia/Perth PYTHONDONTWRITEBYTECODE=1
export EP12="$R/round-05/stage-12/shared" EP15="$R/round-05/stage-15/shared" ARCH15="$R/round-05/stage-15/codex" N15="$R/round-05/stage-15/neon" SRC14="$R/round-05/stage-14/codex"
export PREV="$R/round-05/stage-17/codex" SH="$R/round-05/stage-18/shared"
export MPLCONFIGDIR=${MPLCONFIGDIR:-"$(mktemp -d)"}
