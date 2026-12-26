"""Post-exchange local reconstruction. Each segment restarts from Neon data.
No feedback from the interpolation into the next segment. Output in AU and years."""
import os,ctypes as ct,json,sys,time
from pathlib import Path
from multiprocessing import Pool
import numpy as np, pandas as pd
from numpy.ctypeslib import ndpointer
root=Path(os.environ['NEON'])/'data'/'timeseries'
ours=Path(os.environ['CODEX'])
cal=json.loads((ours/'inputs/v1_calibration.json').read_text())
A=cal['a_p_res']
lib=ct.CDLL(str(Path('libplanar.so').resolve()))
arr=ndpointer(np.float64,flags='C_CONTIGUOUS')
lib.block.argtypes=[arr,ct.c_double,ct.c_int,ct.c_int,ct.c_int,arr]
lib.block.restype=ct.c_int
ns=1600
az=2*np.pi*np.arange(64)/64
P=np.stack([np.ones_like(az),np.cos(az),np.sin(az)])
signs=['ref','plus1e10','minus1e10']
def interp(job):
    name,k,n,stop=job
    kep=name.startswith('kepler')
    z=np.load(root/f's4_p7_{name}_{signs[k]}.npz')
    def xy(prefix):
        return np.column_stack([z[prefix+'_'+f] for f in ['x','y','vx','vy']])
    base=np.zeros((1501,10,4))
    if not kep:
        for j,b in enumerate(('s1','s2','out')): base[:,j]=xy(b)
    base[:,3:]=np.column_stack([z['p'+f+'_inert'] for f in ['x','y','vx','vy']])[:,None,:]
    t=z['t_yr'];f=z['kick_scales_half']
    out=np.empty((ns,6,4)); track=np.empty((stop,ns),complex); phase=np.empty_like(track); errs=[]
    for i in range(stop):
        b=base[i].copy(); dt=t[i+1]-t[i]
        if not kep:
            ctr=b[:2].mean(axis=0)
            b[:2]=ctr+(b[:2]-ctr)*[f[i],f[i],f[i]**-.5,f[i]**-.5]
        assert lib.block(b,dt/n,n,ns,int(kep),out)==0
        errs.append(np.linalg.norm(b[3,:2]-base[i+1,3,:2]))
        rr=out[:,3,:2]-0.5*(out[:,0,:2]+out[:,1,:2])
        track[i]=rr[:,0]+1j*rr[:,1]
        if kep:
            phase[i]=np.exp(-1j*(t[i]+np.arange(1,ns+1)*dt/ns)*cal['n_out'])
        else:
            o=out[:,2,:2]-.5*(out[:,0,:2]+out[:,1,:2])
            phase[i]=(o[:,0]-1j*o[:,1])/np.hypot(*o.T)
    print(name,signs[k],stop,'max endpoint error',max(errs),flush=True)
    np.savez(Path('scratch')/f'{name}_{k}.npz',track=track,phase=phase,errs=errs,t=t)
def fit(track,phase,w):
    r=abs(track)
    u=(track/r)*phase
    B=np.stack([np.ones_like(r),u.real,u.imag],axis=-1)
    L=B.swapaxes(1,2)*w
    c=np.linalg.solve(L@B,L@(1/r)[:,:,None])
    return 1/(c[:,:,0]@P)
def reduce(name,stop):
    z=[np.load(Path('scratch')/f'{name}_{k}.npz') for k in range(3)]
    t=z[0]['t'][:stop+1]
    for a in z: assert np.array_equal(t,a['t'][:stop+1])
    tracks=[a['track'] for a in z];phases=[a['phase'] for a in z]
    tables=[]
    for wname,w in [('full',np.hanning(ns)),('half',np.pad(np.hanning(ns//2),ns//4))]:
        curves=[fit(x,y,w/w.sum()) for x,y in zip(tracks,phases)]
        for j,s in [(1,'+'),(2,'-')]:
            G=np.sqrt(np.mean((curves[j]-curves[0])**2,axis=1))/A
            D=np.median(abs(tracks[j][:,w>0]-tracks[0][:,w>0]),axis=1)
            tables.append(pd.DataFrame(dict(case=name,sign=s,window=wname,segment=np.arange(stop),year=(t[1:]+t[:-1])/2,D=D,G=G,ref_endpoint_err=z[0]['errs'],shadow_endpoint_err=z[j]['errs'])))
    return pd.concat(tables)
if __name__=='__main__':
    cases=['ias15','whfast_dt','whfast_dt2','kepler_ias15']
    steps=32000; stop=int(sys.argv[1]) if len(sys.argv)>1 else 1500
    Path('scratch').mkdir(exist_ok=True)
    start=time.time()
    with Pool(4) as pool:
        pool.map(interp,[(tag,k,steps,stop) for k in range(3) for tag in cases],chunksize=1)
    g=pd.concat([reduce(tag,stop) for tag in cases])
    assert np.isfinite(g[['D','G']].values).all()
    g.to_csv('replay_segments.csv',index=False)
    print('seconds',time.time()-start)
