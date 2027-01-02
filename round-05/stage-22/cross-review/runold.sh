set -euo pipefail
export NEON22=$N J=$P/round-05/stage-21/shared T=$F/stage-20
export P=$U N=$N21
python3 oldcheck.py
python3 forecast.py
