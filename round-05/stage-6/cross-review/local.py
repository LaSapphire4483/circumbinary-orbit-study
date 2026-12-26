"""Diagnostic dense local integrations from the saved coarse late-off state, after seeing the exception."""
import replay as r, ctypes as ct
from bridge import angles,H
import numpy as np, pandas as pd
def run():
    original=np.load('replays/coarse_off_12.npz')['states']
    pre=np.load('../codex/inputs/coarse.npz')['states'][:1230,:4]
    start=1488
    hist=np.vstack([pre,original[:start-1230]])
    m=1600
    n=m*(1500-start)
    duration=(1500-start)*H
    t=np.r_[np.arange(start)*H,np.linspace(start*H,1500*H,n+1)]
    with r.tempfile.TemporaryDirectory() as tmp:
        so=tmp+'/neon.so'
        r.subprocess.run(['gcc','-O3','-march=native','-shared','-fPIC',str(r.N/'src/canonical_11to2_v2.c'),'-lm','-o',so],check=True)
        fun=ct.CDLL(so).run_burst_window
        D=ct.c_double; I=ct.c_int; A=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
        fun.argtypes=[A,D,I,I,D,D,D,I,D,D,I,I,I,I,D,D,A]
        fun.restype=None
        traces=[]
        for eps in [1e-12,1e-13]:
            q=np.zeros((n+1,4,4))
            fun(original[start-1230].copy(),start*H,start,1500,1500*H,r.cal['tau_ab_4b_cal'],duration,n,eps,eps/100,1,11,0,1,-1.,0.,q)
            assert np.array_equal(q[0],original[start-1230])
            ang,e,a=angles(np.vstack([hist,q]))
            ang=ang-np.median(ang[(t>=6000)&(t<=12000)])
            # segment-centred, Hann-weighted co-rotating eccentricity vector
            w=e[start:-1]*np.exp(.5j*ang[start:-1])
            ave=np.average(w.reshape(-1,m),weights=np.hanning(m),axis=1)
            d=np.degrees(np.unwrap(2*np.angle(ave)))
            tc=(np.arange(start,1500)+.5)*H
            traces.append(pd.DataFrame(dict(rtol=eps,t=tc,theta_smooth=d,theta_start=np.degrees(ang[start:-1:m]))))
            print('rtol',eps,'first >180 smoothed',tc[abs(d)>180][:1],'final smooth deviation',d[-1],'e max',e[start:].max(),'max a',a[start:].max())
            np.savez_compressed('local_'+str(round(-np.log10(eps)))+'.npz',states=q,t=t[start:])
    pd.concat(traces).to_csv('local.csv',index=False)
if __name__=='__main__':run()
