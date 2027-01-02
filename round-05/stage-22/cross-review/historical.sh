set -euo pipefail
mkdir -p "$W/old"
export J=$P/round-05/stage-21/shared T=$F/stage-20
export P=$U N=$N21
cd "$W/old"
python3 "$V/raw.py"
for n in B_raw B_quality B_repeat B_distances B_peaks; do cmp "$n.csv" "$V/$n.csv";done
echo 'Reviewed Stage 21 arrays and distances match.'
