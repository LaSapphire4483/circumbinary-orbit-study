"""Targeted cross-replay. Launch inside the review directory."""
from pathlib import Path
import numpy as np, ctypes as ct, json,time,os,subprocess,tempfile
from multiprocessing import get_context
from pathlib import Path
here=Path(__file__).resolve().parent
os.chdir(here)
codex=Path(os.environ.get('C',here.parent/'codex'))
N=here.parent/'neon'
cal=json.loads((codex/'inputs/v1_calibration.json').read_text())
T=cal['t_end']; H=T/1500
def run(job):
    seed,arm,eps,so=job
    t0=time.monotonic()
    lib=ct.CDLL(so)
    D=ct.c_double;I=ct.c_int;A=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    fun=lib.run_migrating_4body_var
    fun.argtypes=[A,I,D,D,D,D,I,I,I,I,D,D,I,A,A,A];fun.restype=None
    z=np.load(codex/f'inputs/{seed}.npz')
    init=np.ascontiguousarray(z['states'][1230,:4].reshape(16))
    q=np.full((271,4,4),np.nan); t=np.full(271,np.nan); L=t.copy()
    fun(init,270,270*H,cal['tau_ab_4b_cal'],eps,eps/100,0 if arm=='base' else 1,
          11,0,1,0 if arm=='base' else -1,0.,6,q,t,L)
    assert np.array_equal(q[0].flatten(),init)
    assert np.isfinite(q).all() and np.isfinite(L).all() and np.max(abs(t-np.arange(271)*H))<1e-7
    outname=Path('replays')/f'{seed}_{arm}_{int(-np.log10(eps))}.npz'
    np.savez_compressed(outname,states=q,time=t+1230*H,ln=L,seed=seed,arm=arm,eps=eps)
    print(outname,round(time.monotonic()-t0,2),flush=True)
if __name__=='__main__':
    Path('replays').mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        so=tmp+'/neon.so'
        subprocess.run(['gcc','-O3','-march=native','-shared','-fPIC',str(N/'src/canonical_11to2_v2.c'),'-lm','-o',so],check=True)
        jobs=[(s,a,e,so) for a in ['off','base'] for e in [1e-13,1e-12] for s in ['coarse','fine']]
        with get_context('fork').Pool(4) as p:p.map(run,jobs)
