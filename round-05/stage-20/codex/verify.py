"""No ephemeris or private Git history needed. Run in the study directory."""
from pathlib import Path
import pandas as pd,numpy as np,subprocess,sys,hashlib,re,base64
def check(s):subprocess.run(['sha256sum','--quiet','-c',s],check=True)
check('registration.sha256');check('raw.sha256')
if Path('MANIFEST.sha256').exists():
    check('MANIFEST.sha256')
    files={l.split(maxsplit=1)[1].removeprefix('./')for l in Path('MANIFEST.sha256').read_text().splitlines()}
    assert files=={str(f)for f in Path('.').rglob('*')if f.is_file() and '__pycache__'not in f.parts and str(f)!='MANIFEST.sha256'}
    for lang in ['zh','en']:
        t=Path('report.'+lang+'.html').read_text()
        assert t.count('<table>')==3 and t.count('data:image/png')==2
        src=re.findall(r'\]\(([^)]+)\)',Path('report.'+lang+'.md').read_text())
        blobs=re.findall(r'(?:src|href)="data:[^"]+?;base64,([^"]+)"',t)
        assert len(src)==len(blobs)>=17
        for u,v in zip(src,blobs):assert Path(u).read_bytes()==base64.b64decode(v,validate=True)
        print(lang,'inline resources',len(blobs))
def table(t):return pd.read_csv(t+'.csv',float_precision='round_trip')
assert len(table('records/source'))==36 and table('records/source').maxrel.max()<1e-9 and table('records/local_check').best.max()<=1e-6
assert table('records/pilot').matrix.max()<=1e-5
assert len(table('guards'))==24 and table('guards').steps.sum()==53760000 and table('guards').guards.sum()==0
for j in range(4):
    for n in (96000,128000):
        with np.load(f'raw/pair_{j}_{n}.npz') as z:
            assert z['complete']==1740 and z['rc']==0 and z['exact'].all()
            assert np.all(z['stats'][:,12]==n)
            assert np.isfinite(z['half']).all() and np.isfinite(z['split']).all()
            assert z['half'].shape==(20,256,24) and z['split'].shape==(20,256,2,2,2,4)
            if j>=2:
                assert z['common'].shape==(64001,17) and z['native'].shape==(n*12//100+2,17)
                with np.load(f'supplement/scalars_{j}_{n}.npz')as v:
                    assert v['values'].shape==(12801,9)
                    assert np.max(abs(v['values'][:,0]-np.linalg.norm(z['common'][::5,12:16],axis=1)))<1e-14
f=table('timing');assert len(f)==24 and len(table('equal_length'))==int(f.nswitch.sum())
assert len(table('local_minima'))==int(f.nloc.sum())
s=table('strength');p=table('paths')
assert len(s)==192 and len(p)==384 and len(table('geometry'))==576
assert np.max(abs(s.dq-(s.lnA-s.lnB)))<1e-12
assert np.max(abs(p.E+p.P-p.delta))<=1e-4
assert max(p.A_v_rel.max(),p.B_v_rel.max())<=1e-4
assert len(table('supplement/refined'))==12
v=table('votes');m=table('verdict');assert len(v)==59
for r in m.itertuples():
    rows=v[(v.part==r.part)&(v.window==r.window)&(v.test==r.test)]
    for q in ('yes','no','unresolved'):assert getattr(r,q)==(rows.result==q).sum()
print('Raw data, probes, closure, grids and component decisions verified')
