import os,hashlib,csv
from pathlib import Path
P=Path(os.environ['P'])
def verify(m,base,scope,complete=False):
    hashes=set()
    for l in m.read_text().splitlines():
        if not l.strip() or l.startswith('#'):continue
        s,f=l.split(maxsplit=1);p=base/f.lstrip('*')
        assert p.resolve().is_relative_to(scope) and p not in hashes and p.is_file(),(m,p)
        assert hashlib.sha256(p.read_bytes()).hexdigest()==s,(m,p)
        hashes.add(p)
    actual={p for p in scope.rglob('*')if p.is_file() and p!=m}
    if complete:assert actual==hashes, (m,actual-hashes,hashes-actual)
    print(m.relative_to(P),len(hashes),'complete' if complete else 'subset',hashlib.sha256(m.read_bytes()).hexdigest())
for src in ('C','N','SRC14','OLD','A','EP12','EP15'):
    root=Path(os.environ[src])
    if src in ('N','OLD'):
        for m in sorted(root.glob('seal*.txt')):verify(m,P,root,m.name=='seal_final.txt')
    else:
        verify(root/'MANIFEST.sha256',root,root,True)
        if src=='C':
            for f in ('inputs.sha256','raw.sha256','records/tables.sha256','records/base-tables.sha256'):verify(root/f,root,root)
