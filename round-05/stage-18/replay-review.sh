#!/usr/bin/env bash
# Run the released Stage 18 post-seal checks with no private ZIP.
set -euo pipefail
umask 077
export PYTHONDONTWRITEBYTECODE=1 TZ=Australia/Perth
here=$(cd "$(dirname "$0")" && pwd)
export REPOSITORY=$(git -C "$here" rev-parse --show-toplevel)
(cd "$REPOSITORY" && sha256sum --quiet -c round-05/stage-18/neon/seal_final.txt)
for d in codex shared cross-review;do (cd "$here/$d";sha256sum --quiet -c MANIFEST.sha256);done
(cd "$here/cross-review";python verify.py)
case "${1:---verify}" in
    --verify) exit 0;;
    --tables-only|--full) ;;
    *) echo 'Choose --verify, --tables-only or --full' >&2;exit 2;;
esac
: "${CACHE12:?Stage 12 expanded ephemeris}" "${CACHE15:?Stage 15 expanded ephemeris}"
export CACHE12 CACHE15
python - "$here" "$1" <<'PY'
import sys,subprocess,os,tempfile,shutil
from pathlib import Path
here=Path(sys.argv[1])
with tempfile.TemporaryDirectory(prefix='r05-s18-public-') as tmp:
    src=Path(tmp)/'source'
    shutil.copytree(here/'cross-review',src)
    script=src/'restore.sh'
    s=script.read_text()
    assert s.count('sha256sum "$Z"')==1
    s=''.join(l for l in s.splitlines(keepends=True) if 'sha256sum "$Z"' not in l)
    i=s.index("import zipfile,os,stat")
    j=s.index("PY\n(cd",i)
    script.write_text(s[:i]+'''import os,shutil
from pathlib import Path
location=Path(os.environ['REPOSITORY'])/'round-05/stage-18/codex'
out=Path(os.environ['C'])
for rel in ['MANIFEST.sha256']+[line.split(maxsplit=1)[1]for line in (location/'MANIFEST.sha256').read_text().splitlines()]:
    assert not Path(rel).is_absolute()and '..'not in Path(rel).parts
    (out/rel).parent.mkdir(parents=True,exist_ok=True)
    shutil.copyfile(location/rel,out/rel)
print('Codex release from',os.environ['C0'])
'''+s[j:])
    result=subprocess.run(['bash',str(src/'reproduce.sh'),sys.argv[2]],env=dict(os.environ,TMPDIR=tmp))
    if result.returncode:
        for log in sorted(Path(tmp).glob('stage18-check.*/review/*.log')):
            print(log.name,log.read_text()[-1200:],file=sys.stderr)
        sys.exit(result.returncode)
PY
