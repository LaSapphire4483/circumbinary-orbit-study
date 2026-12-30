#!/usr/bin/env bash
set -euo pipefail
umask 077
test "$(sha256sum "$Z"|cut -d' ' -f1)" = 95d93723ad47b1a992dfdab7825826caf15667fea116dd98df73a4433f34c23e
test "$(git -C "$R" rev-list -1 "$N0" -- round-05/stage-18/neon/seal_final.txt)" = "$N0"
git -C "$R" merge-base --is-ancestor "$T" "$N0"
for x in "$T:TASK-05-18.md" "$T:TASK-05-18.en.md" "$V:round-05/stage-18/shared" "$N0:round-05/stage-18/neon";do
    ver=${x%%:*};f=${x#*:}
    test "$(git -C "$R" rev-parse "$ver:$f")" = "$(git -C "$R" rev-parse "$N0:$f")"
    git -C "$R" ls-tree -r "$ver" -- "$f"|awk '$1!="100644"&&$1!="100755"{exit 1}'
    git -C "$R" archive "$ver" -- "$f"|tar -xf - -C "$S"
    echo "$x"
done
python - <<'PY'
import zipfile,os,stat
from pathlib import Path
with zipfile.ZipFile(os.environ['Z'])as z:
    assert z.comment.decode()==os.environ['C0'] and z.testzip()is None
    for i in z.infolist():
        if i.is_dir():continue
        assert i.filename.startswith('round-05/stage-18/codex/')and '..' not in Path(i.filename).parts and not stat.S_ISLNK(i.external_attr>>16)
        z.extract(i,os.environ['S'])
    print(z.comment.decode())
PY
(cd "$S";sha256sum -c --quiet round-05/stage-18/neon/seal_final.txt)
(cd "$H";sha256sum --quiet -c MANIFEST.sha256)
(cd "$C";sha256sum --quiet -c MANIFEST.sha256;sha256sum --quiet -c raw.sha256;sha256sum -c --quiet registration.sha256)
cmp "$C/records/TASK-05-18.md" "$S/TASK-05-18.md"
cmp "$C/records/TASK-05-18.en.md" "$S/TASK-05-18.en.md"
for x in stage-17 stage-16 stage-15/shared stage-12/shared;do
    test "$(git -C "$R" rev-parse "$U:round-05/$x")" = "$(git -C "$R" rev-parse "$N0:round-05/$x")"
    git -C "$R" diff --exit-code --quiet "$U" -- "round-05/$x"
done
(cd "$P17";bash replay-review.sh --verify)
