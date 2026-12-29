# Source in a disposable copy. Set R to the complete repository and provide expanded ephemeris caches.
set -eu
: "${R:?Set R to the root of the released repository}"
: "${CACHE12:?Set CACHE12 to the expanded original cells}"
: "${CACHE15:?Set CACHE15 to the expanded extended cells}"
export R CACHE12 CACHE15 TZ=Australia/Perth OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export EP12="$R/round-05/stage-12/shared" EP15="$R/round-05/stage-15/shared" ARCH15="$R/round-05/stage-15/codex" N15="$R/round-05/stage-15/neon" SRC14="$R/round-05/stage-14/codex"
export T="$R/round-05/stage-16" H="$R/round-05/stage-17/shared"
export MPLCONFIGDIR=${MPLCONFIGDIR:-"$(mktemp -d)"} XDG_CACHE_HOME=${XDG_CACHE_HOME:-"$(mktemp -d)"}
