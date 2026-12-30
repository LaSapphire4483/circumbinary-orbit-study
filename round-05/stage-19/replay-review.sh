#!/usr/bin/env bash
# Public checks. Keep both sealed directories and the original private audit unchanged.
set -euo pipefail
umask 077
export TZ=Australia/Perth PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
here=$(cd "$(dirname "$0")" && pwd)
export R=$(cd "$here/../.." && pwd)
export B=$here/codex N=$here/neon V=$R/round-05/stage-18 F=$R/round-05
export T0=2340379322abb6c3474142f981a64a434d635e20 N0=fde00b61340e814775a8211fbb3f2fc35dc308c9
(cd "$R";for f in "$N"/seal*.txt;do sha256sum --quiet -c "$f";done)
(cd "$B";python3 verify.py;cmp records/TASK-05-19.md "$R/TASK-05-19.md")
(cd "$here/cross-review"; bash reproduce.sh --verify)
case "${1:---verify}" in
  --verify) exit 0;;
  --tables|--full) ;;
  *) echo 'Choose --verify, --tables or --full' >&2;exit 2;;
esac
: "${CACHE12:?expanded stage 12 ephemeris}" "${CACHE15:?expanded stage 15 ephemeris}"
export CACHE12 CACHE15 PYTHONPATH="$B"
git -C "$R" merge-base --is-ancestor "$T0" "$N0"
git -C "$R" diff --quiet "$N0" -- round-05/stage-19/neon round-05/stage-18 round-05/stage-{12,15}/shared
(cd "$B";bash audit.sh)
bash "$V/replay-review.sh" --verify
python3 - "$here" "$1" <<'PY'
import os,sys,subprocess as sp,tempfile,shutil
from pathlib import Path
base=Path(sys.argv[1])/'cross-review'
with tempfile.TemporaryDirectory(prefix='r05-19-replay-') as tmp:
    d=Path(tmp);out=d/'review';work=d/'work'
    out.mkdir();work.mkdir()
    os.environ.update(D=tmp,WORK19=str(work),MPLCONFIGDIR=str(work/'mpl'),XDG_CACHE_HOME=str(work))
    for f in [*base.glob('*.py'),base/'native.sh']:shutil.copyfile(f,out/f.name)
    os.chdir(out)
    # The public release contains the Codex files, not its private Git refs.
    # Only skip those three historical commit comparisons in the temporary copy.
    p=Path('lineage.py');s=p.read_text()
    p.write_text(s[:s.index('for pre,names in ')]+s[s.index('# Exact rational'):])
    sp.run(['bash','build.sh'],cwd=os.environ['B'],check=True)
    full=sys.argv[2]=='--full'
    for f in ['native.sh','lineage.py','field.py','archive.py','compare.py','verify_tables.py','consensus.py']+(['replay.py','self_replay.py','extra_guard.py'] if full else []):
        sp.run(['bash' if f.endswith('.sh') else sys.executable,f],check=True)
    tables=sorted(out.glob('*.csv'))
    assert len(tables)==(28 if full else 25)
    diff=[p.name for p in tables if p.read_bytes()!=(base/p.name).read_bytes()]
    print('Recomputed tables',len(tables),'byte differences',diff)
    if diff:raise SystemExit('Check numerical environment and reported discrepancies')
PY
