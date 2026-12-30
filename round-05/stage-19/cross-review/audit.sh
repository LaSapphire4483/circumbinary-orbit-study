#!/bin/bash
set -eu
cd "$R"
git merge-base --is-ancestor "$H0" "$T0";git merge-base --is-ancestor "$T0" "$N0"
git diff --quiet "$U0" "$N0" -- round-05/stage-18/shared
git diff --quiet "$H0" "$N0" -- round-05/stage-18
git diff --quiet "$T0" "$N0" -- TASK-05-19.md TASK-05-19.en.md
git diff --quiet "$T0" -- TASK-05-19.md TASK-05-19.en.md round-05/stage-{12,15}/shared round-05/stage-18
bash "$V/replay-review.sh" --verify
for i in 12 15;do
   s="$F/stage-$i/shared"
   (cd "$s";sha256sum --quiet -c MANIFEST.sha256)
   if [ "$i" = 12 ];then dir=$CACHE12;else dir=$CACHE15;fi
   (cd "$dir";sha256sum --quiet -c "$s/cells.sha256";wc -l "$s/cells.sha256")
done
(cd "$D/snapshot"; for f in "$N"/seal*.txt;do sha256sum -c --quiet "$f"; wc -l "$f"; done)
(cd "$B";sha256sum --quiet -c MANIFEST.sha256;sha256sum --quiet -c registration.sha256;sha256sum --quiet -c raw.sha256;cmp records/TASK-05-19.md "$R/TASK-05-19.md"; bash build.sh)
python3 - <<'PY'
import os,subprocess as s,hashlib,zipfile
from pathlib import Path
env=os.environ
z=zipfile.ZipFile(env['S']);assert z.comment.decode()==env['C0']
assert hashlib.sha256(Path(env['S']).read_bytes()).hexdigest()=='6f29c939d2ac356776655a239bc5b1eae02251e8070801582817b806dfd4af2b'
g=lambda root,*args:s.check_output(['git','-C',env[root],*args])
for f in z.namelist():
 if not f.endswith('/'):assert z.read(f)==(Path(env["W"])/f).read_bytes()==g('W','show',env['C0']+':'+f)
print('Codex zip, bytes and git checked',z.comment)
for rev in g('R','rev-list','--reverse',env['T0']+'..'+env['N0']).decode().split():
 print(rev, g('R','diff','--name-only',rev+'^',rev,'--','round-05/stage-19/neon/').decode().splitlines()[:3])
for rev,f in [('d21924c','seal_A_prereg'),('64725d0','seal_A_final'),('ff429d5','seal_B_prereg'),(env['N0'],'seal_final')]:
 fn='round-05/stage-19/neon/'+f+'.txt'
 ver=g('R','show',rev+':'+fn)
 print(rev,f,'same as final?',ver==(Path(env['D'])/'snapshot'/fn).read_bytes())
 for line in ver.decode().splitlines():
  h,path=line.split();assert path.startswith('round-05/stage-19/neon/') and hashlib.sha256(g('R','show',rev+':'+path)).hexdigest()==h
  if g('R','show',rev+':'+path)!=(Path(env['D'])/'snapshot'/path).read_bytes():print('changed',path)
 if rev==env['N0']:assert set(g('R','ls-tree','--name-only','-r',rev,'--','round-05/stage-19/neon').decode().splitlines())==set([l.split()[1]for l in ver.decode().splitlines()]+[fn])
PY
