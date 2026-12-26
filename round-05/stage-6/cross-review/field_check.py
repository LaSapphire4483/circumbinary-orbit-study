"""Compare the signed removal on identical phase-space samples and rescore with physical velocities."""
from pathlib import Path
import numpy as np, pandas as pd, os, ctypes as ct, tempfile, subprocess
from bridge import C,angles,H
D=ct.c_double
I=ct.c_int
P=ct.POINTER(D)
class St(ct.Structure):
    _fields_=[(s,D) for s in 'xyuv']
def library(src,name):
    subprocess.run(['gcc','-shared','-O3','-march=native','-fPIC','-I../codex/src',src,'-lm','-o',name],check=True)
    return ct.CDLL(name)
def evaluate(Q):
    cm=.5*(Q[0]+Q[1])
    p=Q[3]-cm
    r=Q[1,:2]-Q[0,:2]
    beta=np.arctan2(r[1],r[0]); r2=r@r
    a=St()
    v=cf(St(*p),r2,beta,11,ct.byref(a))
    b=(D*4)();h=D();e=D()
    nf(*p,np.sqrt(r2),beta,0.,1,11,0,-1.,0.,ct.byref(h),b,ct.byref(e))
    return np.array([v,a.x,a.y,a.u,a.v]),np.array([h.value,*b])
def event(q):
    t=np.arange(len(q))*H
    a=angles(q)[0]
    d=np.degrees(a-np.median(a[(t>=6000)&(t<=12000)]))
    hit=t[(t>6000)&(abs(d)>180)]
    return hit[0] if len(hit) else np.nan
with tempfile.TemporaryDirectory() as d:
    cf=library('../codex/extra/extended.c',d+'/c.so').field
    cf.argtypes=[St,D,D,I,ct.POINTER(St)]
    cf.restype=D
    nf=library('../neon/src/canonical_11to2_v2.c',d+'/n.so').eval_point_diagnostics
    nf.argtypes=[D]*7+[I,I,I,D,D,P,P,P]
    nf.restype=None
    rows=[]; data=[]; physical=[]
    for s in ['coarse','fine']:
        states=np.load(C/f'inputs/{s}.npz')['states']
        for k,q in enumerate(states[1230:,:4]):
            a,b=evaluate(q)
            data.append([s,k+1230,*a,*b])
    cols=['H','dx','dy','dpx','dpy']
    df=pd.DataFrame(data,columns=['seed','segment']+[l+k for l in ['codex_','neon_'] for k in cols])
    assert np.isfinite(df.iloc[:,2:]).all().all()
    df.to_csv('same_states.csv',index=False)
    for what,part in [('potential',cols[:1]),('velocity',cols[1:3]),('momentum_rate',cols[3:])]:
        c,n=[df[[l+k for k in part]].values for l in ['codex_','neon_']]
        rows.append([what,len(c),np.linalg.norm(n-c)/np.linalg.norm(c),np.max(abs(n-c)),np.max(abs(c))])
    out=pd.DataFrame(rows,columns=['block','n','relative_L2','max_abs_diff','max_abs_codex'])
    print(out.to_string(index=False))
    out.to_csv('field_agreement.csv',index=False)
    for file in sorted(Path('replays').glob('*_off_*.npz')):
        f=np.load(file)
        s=str(f['seed'])
        q=np.vstack([np.load(C/f'inputs/{s}.npz')['states'][:1230,:4],f['states']])
        u=np.array([evaluate(r)[1][1:3] for r in q[1230:]])
        t0=event(q)
        q[1230:,3,2:]+=u
        physical.append([s,float(f['eps']),t0,event(q),np.linalg.norm(u,axis=1).max()])
    events=pd.DataFrame(physical,columns=['seed','rtol','canonical','kinematic','max_correction'])
    events.to_csv('velocity_check.csv',index=False)
    print(events.to_string(index=False))
