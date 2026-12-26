"""Retain numeric reproducibility check. Only add an integer count on guard entry."""
import replay as r
import numpy as np
from bridge import angles
src=(r.N/'src/canonical_11to2_v2.c').read_text()
pat='if (inv_a <= 0.2 || u >= 0.1936) {'
assert src.count(pat)==1
src='volatile long guard_count=0;\n'+src.replace(pat,pat+' ++guard_count;')
here=r.here
orig=np.load(here/'replays/coarse_off_12.npz')
with r.tempfile.TemporaryDirectory() as tmp:
    a=r.Path(tmp)
    (a/'src.c').write_text(src)
    so=tmp+'/guard.so'
    r.subprocess.run(['gcc','-I'+str(r.N/'src'),'-O3','-march=native','-shared','-fPIC',str(a/'src.c'),'-lm','-o',so],check=True)
    lib=r.ct.CDLL(so)
    r.os.chdir(a)
    (a/'replays').mkdir()
    r.run(('coarse','off',1e-12,so))
    repeat=np.load(a/'replays/coarse_off_12.npz')
    same=all(np.array_equal(orig[k],repeat[k]) for k in ('states','ln','time'))
    hits=r.ct.c_long.in_dll(lib,'guard_count').value
    q=repeat['states']
    print('same',same,'guard hits',hits,'max absolute change',abs(q-orig['states']).max())
    r.os.chdir(here)
    np.savez_compressed('counter.npz',same=same,hits=hits,states=q,ln=repeat['ln'])
