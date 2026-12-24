#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
. ./env.sh
dest=$(mktemp -d ./replay-XXXXXX)
echo "Replaying in $dest"
cp -r input src pilot freeze.txt protocol.*.md "$dest/"
cd "$dest"
mkdir -p data/runs figures
tail -n +2 freeze.txt | sha256sum --check
python src/orbit.py
python src/orbit.py I2,0,125 I2,7,250 I2,15,250
python src/orbit.py I2,15,125
python src/check.py
python src/diagnosis.py
python src/resonance.py
python src/branch.py
python src/plot.py
python src/verify.py
