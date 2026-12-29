#!/usr/bin/env bash
# Run the previously private review against the released files. Only the temporary restore script changes.
set -euo pipefail
umask 077
here=$(cd "$(dirname "$0")" && pwd)
export R=$(git -C "$here" rev-parse --show-toplevel)
export PUBLIC_C="$here/codex"
(cd "$PUBLIC_C";sha256sum --quiet -c MANIFEST.sha256)
(cd "$here/cross-review";sha256sum --quiet -c MANIFEST.sha256;python verify.py)
(cd "$R";sha256sum --quiet -c round-05/stage-17/neon/seal_final.txt)
if [ "${1:---verify}" = --verify ];then exit 0;fi
src=$(mktemp -d)
cp -a "$here/cross-review/." "$src/"
python - "$src/restore.sh" <<'ADAPT'
from pathlib import Path
import sys
p=Path(sys.argv[1])
s=p.read_text()
assert s.count('sha256sum "$Z"')==1 and s.count('with zipfile.ZipFile')==1
s=''.join(line for line in s.splitlines(keepends=True)if 'sha256sum "$Z"'not in line)
start=s.index('import os,zipfile,hashlib')
end=s.index('for p in "$C"',start)
p.write_text(s[:start]+'''import os,shutil
from pathlib import Path
src,dst=(Path(os.environ[x])for x in ['PUBLIC_C','C'])
for f in ['MANIFEST.sha256']+[line.split(maxsplit=1)[1]for line in (src/'MANIFEST.sha256').read_text().splitlines()]:
    assert not Path(f).is_absolute() and '..' not in Path(f).parts
    (dst/f).parent.mkdir(parents=True,exist_ok=True)
    shutil.copyfile(src/f,dst/f)
print('Archived Codex',os.environ['J'])
PY
'''+s[end:])
ADAPT
bash "$src/reproduce.sh" "$@"
