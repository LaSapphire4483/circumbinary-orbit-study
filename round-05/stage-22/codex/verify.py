"""Checks the sealed directory offline. Replaying old references also takes the pinned parent files."""
import numpy as np, pandas as pd, hashlib, sys, csv
from pathlib import Path
import subprocess as sp
assert __debug__
def rd(k):return pd.read_csv(k+'.csv',float_precision='round_trip')
def check(f):sp.run(['sha256sum','--quiet','-c',f],check=True)
for x in ('freeze.sha256','analysis.sha256','raw.sha256'):check(x)
if Path('MANIFEST.sha256').exists():
    check('MANIFEST.sha256')
    actual={str(f)for f in Path('.').rglob('*') if f.is_file()and '__pycache__'not in f.parts and f.name not in ['MANIFEST.sha256','seal_final.txt']}
    assert actual=={l.split('  ',1)[1].removeprefix('./') for l in Path('MANIFEST.sha256').read_text().splitlines()}
a=rd('runs')
assert len(a)==72 and len(set(a.run))==72 and len(list(Path('raw').glob('*.npz')))==72
assert a.steps.sum()==161280000 and a.exact.sum()==24 and (a.stop==1740).all()and (a.rc==0).all()
assert a.emax.max()<.44 and a.hmax.max()<.21 and a.amin.min()>0 and a.amax.max()<5
for item in a.itertuples():
    f=Path('raw')/(item.run+'.npz')
    assert hashlib.sha256(f.read_bytes()).hexdigest()==item.file
    with np.load(f)as z:
        assert z['samples'].shape==(20,256,3 if item.exact else 9,4)
        assert z['rc']==0 and (z['audit'][:,4]==item.n).all()
        assert z['initial'].shape==(9,4)
        if item.exact:assert item.difference==0.
        else:assert hashlib.sha256(z['samples'].tobytes()).hexdigest()==item.samples
def pri(y):return y[y.window.isin(['1740','late'])]
x=rd('observations')
assert len(x)==72*23*4 and x.col.max()<=.01 and x.grid.max()<=.1
assert pri(x).col.max()<5.65e-6 and pri(x).grid.max()<4e-9
assert len(rd('forecast'))==96 and len(rd('heldout'))==96
r=rd('boundaries')
assert len(r)==3312 and r.bracket_ok.all()
assert len(pri(r))==288 and pri(r).resolved.all()
assert len(r[~r.mesh_ok])==29 and len(pri(r)[~pri(r).mesh_ok])==2
z=rd('root_substitution')
assert len(z)==920 and z.residual.max()<1.e-8 and z.error.max()<1e-7
f=pri(rd('votes'))
assert len(f)==26 and set(f[f.status=='fail'].prediction)=={'S_separate','P_1_drho'} and (f.status=='pass').sum()==24
assert (pri(rd('threshold_swaps')).groupby('window').flip.sum()==10).all()
for k in ['zh','en']:
    p=Path('directions.'+k+'.png')
    assert p.read_bytes().startswith(b'\x89PNG')
print('Checks passed. 72 fresh integrations, 24 original control references, 96 frozen forecast rows, 920 substitutions.')
