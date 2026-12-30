"""Verify archived tables and self-contained reports without compiling or reading ephemerides."""
import numpy as np,pandas as pd,re,subprocess,sys,base64,hashlib
from pathlib import Path
def table(path):return pd.read_csv(path+'.csv',float_precision='round_trip')
for m in ('registration.sha256','raw.sha256','supplement/raw.sha256','MANIFEST.sha256'):
    if m=='MANIFEST.sha256'and '--building' in sys.argv:continue
    subprocess.run(['sha256sum','--quiet','-c',m],check=True)
    if m=='MANIFEST.sha256':
        files={s.split(maxsplit=1)[1].removeprefix('./')for s in Path(m).read_text().splitlines()}
        assert files=={str(p)for p in Path('.').rglob('*')if p.is_file()and str(p)!=m and '__pycache__' not in p.parts}
for lang in ('en','zh'):
    p=Path('report.'+lang)
    md=Path(str(p)+'.md').read_text()
    html=Path(str(p)+'.html').read_text()
    assert html.count('<table>')==3 and '<script' not in html
    src=re.findall(r'\]\(([^)]+)\)',md)
    data=re.findall(r'(?:src|href)="data:[^"]+?;base64,([^"]+)"',html)
    assert len(data)==len(src)>=17 and html.count('data:image/png;')==2
    for name,code in zip(src,data):
        assert Path(name).read_bytes()==base64.b64decode(code,validate=True),name
    print(lang,len(src),'embedded resources verified')
a=table('validation')
assert a.steps.sum()==35840000 and len(a)==20 and a[a.model=='Y'].exact.all()
assert a.max_column_rel.max()<.01 and a.max_e.max()<.44 and a.max_rho_binary.max()<.21
assert len(table('local_check'))==84 and table('local_check').best.max()<=1e-6
assert table('pilot').matrix.max()<1.e-5
primary=list(Path('raw').glob('*.npz'));supp=list(Path('supplement').glob('wide_*.npz'))
assert len(primary)==16 and len(supp)==20
for p in primary:
    with np.load(p)as z:
        assert z['samples'].shape==(20,256,6,4) and z['stopped']==1740 and not z['timeout']
        assert np.isfinite(z['samples']).all() and np.all(z['stats'][:,4]==z['n'])
        if int(z['center'])>=2 and str(z['model'])=='Y':
            assert np.array_equal(z['extra'][:,24::25],z['samples'][9:11])
for p in supp:
    with np.load(p)as z:
        assert z['hi'].shape==z['lo'].shape==(11,256,4) and z['precision']>=64
        assert not z['stats'][:,[1,3]].any()and np.all(z['stats'][:,2]==z['n'])
m=table('metrics')
assert len(m)==480 and m.identity_rel.max()<1e-9
assert (m.numeric).all() and abs(m.length_share+m.orientation_share-1).max()<1.e-9
v=table('votes');u=table('verdict')
for r in u.itertuples():
    t=v[(v.test==r.test)&(v.model==r.model)&(v.window==r.window)]
    assert len(t)==r.yes+r.no+r.unresolved and (t.result=='yes').sum()==r.yes and (t.result=='no').sum()==r.no
assert len(table('transfer'))==20 and len(table('troughs'))==40 and len(table('supplement/comparison'))==24
print('Inventory, controls, gates and archived arrays verified')
