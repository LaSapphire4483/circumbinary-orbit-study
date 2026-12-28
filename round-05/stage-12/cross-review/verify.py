"""Verify archived files, the common sampler in all three builds, and optional coefficient cache."""
from pathlib import Path
import os,subprocess,hashlib,csv,ctypes as ct,sys,tempfile,shutil
import numpy as np
A=Path(__file__).resolve().parent
S=A.parent; root=S.parents[1]; C=S/'codex'; N=S/'neon'; P=S/'shared'
def hashfile(p):
    with p.open('rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()
def check(m,b,allfiles=False):
    records=set()
    for line in m.read_text().splitlines():
        sha,f=line.split(None,1)
        path=(b/f).resolve()
        assert path.is_relative_to(b.resolve()) and path not in records and hashfile(path)==sha,path
        records.add(path)
    if allfiles:
        assert records=={p.resolve() for p in m.parent.rglob('*') if p.is_file() and p!=m and '__pycache__' not in p.parts}
    print(m.name,len(records),'verified')
for m in sorted(N.glob('seal*.txt')):check(m,root,m.name=='seal_final.txt')
check(C/'MANIFEST.sha256',C,True)
check(P/'MANIFEST.sha256',P,True)
assert hashfile(P/'anchors.bin')=='93cb90f83ad87dcb386016f766df70b208c6ca5754fffc52ea50197de9b9bdf9'
os.environ.update(EP12=str(P),PYTHONDONTWRITEBYTECODE='1')
sys.dont_write_bytecode=True
subprocess.run([sys.executable,'sealcheck.py'],cwd=C,check=True)
subprocess.run([sys.executable,'validate.py'],cwd=P,check=True)
if 'CACHE12' not in os.environ:
    print('Set CACHE12 for all 200 block checks and compiled probe comparisons.')
    sys.exit(0)
cache=Path(os.environ['CACHE12'])
check(P/'cells.sha256',cache)
with tempfile.TemporaryDirectory() as temp:
    for which in ('neon','codex','codexWide'):
        so=Path(temp)/(which+'.so')
        opts=['-std=c11','-O3','-march=native','-fno-math-errno','-ffp-contract=off','-fno-fast-math','-shared','-fPIC']
        if which=='neon':
            args=[N/'src/planet_ephem_s12b.c','-lquadmath']
        else:
            args=['-I',P,C/'src/frozen.c']+(['-DWIDE'] if which.endswith('Wide') else [])
        subprocess.run(['gcc',*opts,*args,'-lm','-o',so],check=True)
        fn=getattr(ct.CDLL(str(so)),'probe_ep_double' if which=='neon' else 'probe12')
        fn.argtypes=[ct.c_void_p,ct.c_int,ct.c_double,ct.c_int,ct.c_void_p];fn.restype=None
        table=list(csv.reader((P/'probes.csv').read_text().splitlines()))[1:];last=None
        assert len(table)==336
        for seg,n,i,c,*expected in table:
            if last!=seg:
                block=np.fromfile(cache/(seg+'.cells'),dtype=np.uint8);last=seg
            out=np.zeros(12)
            fn(block.ctypes.data,int(i),float(c),int(n),out.ctypes.data)
            assert out.tobytes()==np.asarray([float.fromhex(x) for x in expected]).tobytes()
        sample=np.zeros(12);block=np.fromfile(cache/'1300.cells',dtype=np.uint8)
        fn(block.ctypes.data,0,0.,96000,sample.ctypes.data)
        anchor=np.fromfile(P/'anchors.bin',dtype='<f8').reshape(-1,12,2)
        print(which, '336 x 12 bitwise exact','first sample vs post-kick and pre-kick high words',np.max(abs(sample-anchor[1,:,0])),np.max(abs(sample-anchor[0,:,0])))
