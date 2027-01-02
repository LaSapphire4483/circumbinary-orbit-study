"""Integrity and consistency from the distributed files, with no Git or original ephemeris access."""
import hashlib,csv,re,sys,base64,subprocess
from pathlib import Path
import numpy as np
assert __debug__
def check(name):subprocess.run(['sha256sum','--quiet','-c',name],check=True)
def data(k):return list(csv.DictReader(Path(k+'.csv').open()))
def sha(b):return hashlib.sha256(b).hexdigest()
for path in ['registration.sha256','raw.sha256']:check(path)
if Path('MANIFEST.sha256').exists():
    check('MANIFEST.sha256')
    covered={s.split('  ',1)[1].removeprefix('./')for s in Path('MANIFEST.sha256').read_text().splitlines()}
    actual={str(p)for p in Path('.').rglob('*')if p.is_file() and '__pycache__'not in p.parts and p.name not in ('MANIFEST.sha256','seal_final.txt')}
    assert actual==covered,(actual-covered,covered-actual)
jobs=data('runs')
assert len({x['run']for x in jobs})==len(jobs)==136
assert sum(x['executed']=='1'for x in jobs)==116 and sum(x['exact']=='True'for x in jobs)==4
assert sum(x['allow_s20_reuse']=='1'for x in jobs)==20
assert len(list(Path('raw').glob('*.npz')))==116
for x in jobs:
    if x['executed']=='1':
        with np.load('raw/'+x['run']+'.npz',allow_pickle=False)as z:
            a=z['samples'];b=z['audit'];n=int(x['n'])
            assert z['job']==x['run'] and z['n']==n and z['code']==int(x['rc'])
            assert a.shape==(int(x['stopped'])-1720,256,6,4) and len(a)==z['complete']-1720
            assert sha(a.tobytes())==x['sample_hash'] and np.isfinite(a).all()
            assert int(b[:,4].sum())==int(x['steps']) and np.all(b[:len(a),4]==n)
            assert np.max(b[:,0])<=.44**2 and np.max(b[:,1])<=.21**2 and np.min(b[:,2])>0 and np.max(b[:,3])<5
    else:assert len(x['file_hash'])==len(x['sha20'])==64
p=data('prefix')
assert len(p)==8 and all(a['exact']=='True'for a in p)
assert len(data('quality'))==136
assert all(abs(float(r['length'])+float(r['logterm'])-float(r['Cq']))<1e-12 for r in data('curvature'))
for m in data('observations'):
    if m['valid']=='True':
        assert abs(float(m['length_sq'])+float(m['angle_sq'])-float(m['rho'])**2)<1e-13
        assert (m['near']=='True')==(float(m['rho'])<=.02)
        assert (m['phase_ok']=='True')==(min(float(m['phaseA']),float(m['phaseB']))>=.9)
        assert float(m['grid'])<=.10 and float(m['col'])<=.01
for r in data('contrasts'):
    a,b=float(r['x96']),float(r['x128'])
    assert (r['resolved']=='True')==(r['valid']=='True'and a*b>0 and abs(b)>max(1e-6,5*abs(b-a)))
assert len(data('aggregate'))==6
assert len(data('tests/jacobian'))==112 and len(data('tests/kepler'))==32
if Path('report.zh.html').exists():
    for lang in ['zh','en']:
        text=Path('report.'+lang+'.html').read_text()
        assert 'data:image/png' in text
        links=re.findall(r'\]\(([^)]+)\)',Path('report.'+lang+'.md').read_text())
        content=re.findall(r'(?:href|src)="data:[^"]*?;base64,([^"]+)"',text)
        assert len(links)==len(content)
        for x,y in zip(links,content):assert Path(x).read_bytes()==base64.b64decode(y,validate=True)
print('Data, references, controls, curvature and classification checks passed')

if Path('seal_final.txt').exists():
    root='round-05/stage-21/codex/'
    inventory={}
    for entry in Path('seal_final.txt').read_text().splitlines():
        h,name=entry.split('  ',1)
        assert name.startswith(root)
        key=name[len(root):]
        assert key not in inventory
        inventory[key]=h
    assert set(inventory)==actual|{'MANIFEST.sha256'}
    assert all(sha(Path(k).read_bytes())==h for k,h in inventory.items())
    print('Final inventory verified',len(inventory))
if Path('report.zh.md').exists():
    subprocess.run([sys.executable,'tests/report.py'],check=True)
