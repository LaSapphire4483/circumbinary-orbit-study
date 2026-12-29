#!/bin/bash
set -euo pipefail
. ./environment.sh
sha256sum --quiet -c registration.sha256
here=$PWD
(cd "$R"; sha256sum --quiet -c "$here/records/task.sha256";sha256sum --quiet -c round-05/stage-16/neon/seal_final.txt)
for dir in "$T/codex" "$T/follow-up" "$T/cross-review" "$H" "$SRC14" "$ARCH15" "$EP12" "$EP15";do (cd "$dir";sha256sum --quiet -c MANIFEST.sha256);done
for f in starts.bin starts.csv perturbed.bin perturbed.csv plan.csv;do cmp "$H/$f" "inputs/$f";done
cmp "$T/shared/states.bin" inputs/states.bin
for f in lanes.c map.c stage.c table.h;do cmp "$T/codex/src/$f" "src/$f";done
cmp "$T/codex/driver.py" driver.py
python "$H/verify_starts.py" "$T"
tmp=$(mktemp -d)
cp inputs/starts.* "$H/design.py" "$tmp/"
(cd "$tmp";python design.py)
for f in perturbed.bin perturbed.csv plan.csv; do cmp "$tmp/$f" "inputs/$f";done
