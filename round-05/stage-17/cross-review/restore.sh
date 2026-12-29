set -euo pipefail
test "$(sha256sum "$Z"|cut -d' ' -f1)" = 07b269a5a04bb5fbc7731acf0f20c66e1ae60ca5d405437b89d061db2536fe67
git -C "$R" cat-file -e "$NE:round-05/stage-17/neon/seal_final.txt"
for sp in "$T:TASK-05-17.md" "$T:TASK-05-17.en.md" "$V:round-05/stage-17/shared" "$NE:round-05/stage-17/neon" "$T:round-05/stage-16" "$U:round-05/stage-14" "$U:round-05/stage-15" "$U:round-05/stage-12/shared";do
    ver=${sp%%:*};f=${sp#*:}
    git -C "$R" ls-tree -r "$ver" -- "$f" | awk '($1!="100644" && $1!="100755"){bad=1}END{exit bad}'
    git -C "$R" archive --format=tar "$ver" -- "$f" | tar -xf - -C "$S"
    printf "%s %s\n" "$ver" "$f"
done
python - <<'PY'
import os,zipfile,hashlib
from pathlib import Path
with zipfile.ZipFile(os.environ["Z"]) as z:
    assert z.comment.decode()==os.environ['J'] and z.testzip() is None
    for f in z.namelist():
        if f.endswith('/'):continue
        assert f.startswith('round-05/stage-17/codex/') and '..' not in Path(f).parts
        z.extract(f,os.environ['S'])
    print('Codex',z.comment.decode())
PY
for p in "$C" "$H" "$B/codex" "$B/cross-review" "$B/follow-up" "$B/shared" "$EP12" "$EP15" "$F/stage-14/codex" "$F/stage-15/codex";do
    (cd "$p";sha256sum --quiet -c MANIFEST.sha256;wc -l MANIFEST.sha256)
done
(cd "$S";sha256sum --quiet -c round-05/stage-16/neon/seal_final.txt;sha256sum --quiet -c round-05/stage-17/neon/seal_final.txt)
(cd "$C";python verify_archive.py)
(cd "$H";python verify_starts.py "$B")
