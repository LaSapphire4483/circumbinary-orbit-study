set -eu
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for f in round-05/stage-11/codex/inputs/v1_calibration.json round-05/stage-11/codex/inputs/p2_p09_L20_w11_1000_tol13.npz round-05/stage-8/neon/src/hansen_s8_L20.h round-05/stage-7/neon/data/p2_states/pre1230_own_p09.npz round-05/stage-8/neon/data/p2_states/p2_p09_L20_w11_1000_tol13.npz;do mkdir -p "$P/$(dirname "$f")";git -C "$R" show "$T:$f" > "$P/$f";done
cmp "$C/inputs/pre1230_own_p09.npz" "$P/round-05/stage-7/neon/data/p2_states/pre1230_own_p09.npz"
cmp "$C/inputs/p2_p09_L20_w11_1000_tol13.npz" "$P/round-05/stage-8/neon/data/p2_states/p2_p09_L20_w11_1000_tol13.npz"
for f in seal_A_prereg.txt seal_A_final.txt seal_B_prereg.txt seal_final.txt; do
 s=$(git -C "$R" rev-list -1 "$V" -- round-05/stage-15/neon/$f)
 test "$(git -C "$R" rev-parse "$s:round-05/stage-15/neon/$f")" = "$(git -C "$R" rev-parse "$V:round-05/stage-15/neon/$f")"
 echo "$f $s"
done
sh "$EP12/compile.sh" -shared -fPIC -I"$EP12" "$C/src/stage.c" -o "$L/ck.so"
sh "$EP12/compile.sh" -shared -fPIC "$N/src/extended_rk8_s15b.c" -o "$L/nk.so"
(cd "$CACHE12";sha256sum --quiet -c "$EP12/cells.sha256";echo '200 old cell hashes passed')
(cd "$CACHE15";sha256sum --quiet -c "$EP15/cells.sha256";echo '400 new cell hashes passed')
(cd "$EP15";python validate.py > "$L/validation.json";cmp validation.json "$L/validation.json";echo 'Extension validation reproduced')
cp -a "$C" "$L/rescore"
(cd "$L/rescore";sh rescore.sh > "$L/rescore.log";sha256sum --quiet -c MANIFEST.sha256;echo 'Codex rescore verified')
