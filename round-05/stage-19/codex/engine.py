"""Independent local flow derivative and two-body control for Stage 19."""
import os,sys,csv,hashlib,ctypes as ct,time,platform,subprocess,multiprocessing as mp
from pathlib import Path
from itertools import product
import numpy as np
import pandas as pd
import scipy
from scipy.integrate._ivp import dop853_coefficients as dc
R=Path(os.environ['R']);F=R/'round-05';U=F/'stage-18';SH=U/'shared'
work=Path(os.environ['WORK19'])
ep=[F/f'stage-{i}/shared' for i in [12,15]]
cache=[Path(os.environ['CACHE12']),Path(os.environ['CACHE15'])]
units=np.array([.3,.3,2*np.pi/np.sqrt(.3),2*np.pi/np.sqrt(.3)])
H=15.496846586151104;mu=4*np.pi**2
def read(x):return pd.read_csv(x,float_precision='round_trip')
def save(file,rows):
    d=pd.DataFrame(rows);d.to_csv(file+'.csv',index=False);return d
def sha(data):return hashlib.sha256(data).hexdigest()
def same(a,b):return a.shape==b.shape and a.dtype==b.dtype and a.tobytes()==b.tobytes()
def norm(x):return np.linalg.norm(x,axis=-1)
def vec(r,pre):return np.array([float.fromhex(getattr(r,pre+'_'+a)) for a in ['x','y','px','py']])
starts=np.fromfile(SH/'states.bin','<f8').reshape(-1,4)
centres=read(SH/'centers.csv');pairs=read(SH/'pairs.csv')
base=starts[::33].copy()
def target(j):
    a=pairs.query('center==@j and direction=="direct"')
    v=vec(a.iloc[0],'v');assert same(vec(a.iloc[1],'v'),v)
    return v
v0=[target(j)for j in range(4)]
def seed(j):return str(centres.iloc[j].seed)
def meta(j):return dict(center=j,seed=seed(j),source=centres.iloc[j].source)
def initial(j):
    p=np.vstack([base[j],np.diag(units),v0[j]*units])
    assert np.array_equal(p[1:5]/units,np.eye(4))
    return p
tags={(j,n,model):f'{model}_{j}_{n}'for j,n,model in product(range(4),[96000,128000],['Y','Yminus10'])}
hashes={int(k.split('.')[0]):h for folder in ep for h,k in [r.split()for r in (folder/'cells.sha256').read_text().splitlines()]}
def grid(seg):
    x=np.fromfile(cache[int(seg>=1500)]/f'{seg}.cells','u1')
    assert len(x)==22609920 and sha(x)==hashes[seg]
    return x
def address(x):
    assert x.flags.c_contiguous
    return x.ctypes.data
A,B,C=[np.ascontiguousarray(u) for u in (dc.A[:12,:12],dc.B,dc.C[:12])]
L=ct.CDLL(str(work/'tangent.so'))
ptr=ct.c_void_p;i=ct.c_int;d=ct.c_double
L.integrate.argtypes=[ptr,i,i,i,i]+[ptr]*6
L.sample.argtypes=[ptr,ptr,i,d,ptr]
L.probe.argtypes=[ptr,i,d,i,ptr];L.probe.restype=None
L.anchors.argtypes=[ptr,i,ptr];L.anchors.restype=None
anchors=np.fromfile(ep[1]/'anchors.bin','<f8').reshape(-1,3,4,2)[220*65:240*65+1:65,:,:,0].copy()
assert anchors.shape==(21,3,4)
cm=anchors[0,:2].mean(0)
def bg256():
    f=work/'bg256.npy'
    if not f.exists():
        a=np.empty((20,256,3,4))
        for j in range(20):
            g=grid(1720+j);L.anchors(address(g),256,address(a[j]));a[j,-1]=anchors[j+1]
        np.save(f,np.concatenate([anchors[0:1],a.reshape(-1,3,4)]))
    a=np.load(f);assert same(a[::256],anchors)
    return a
def segment(p,g,n,model,seg,m):
    mode={'K':0,'Y':1,'Yminus10':2}[model]
    dense=np.empty((m,6,4));diag=np.zeros(5);before=time.monotonic()
    err=L.integrate(address(g),n,mode,int(seg==1720),m,*map(address,[A,B,C,p,dense,diag]))
    dt=time.monotonic()-before
    if err or diag[4]!=n or not np.isfinite(dense).all() or not same(p,dense[-1]):
        raise ValueError((seg,n,model,err,diag))
    return dense,np.r_[diag,dt]
def elements(y): # Kepler energy and angular momentum
    return np.sum(y[...,2:]**2,axis=-1)/2-mu/norm(y[...,:2]),y[...,0]*y[...,3]-y[...,1]*y[...,2]
def two_body(p,epochs):
    # Elliptic f,g solution using delta eccentric anomaly. Keep revolution number fixed locally.
    x,v=p[:2],p[2:];r=np.sqrt(x@x);a=1/(2/r-v@v/mu);n=np.sqrt(mu/a**3)
    s0=x@v/(n*a*a);c0=1-r/a
    M=n*np.asarray(epochs)*H;M=M-(2*np.pi)*np.rint(M.real/(2*np.pi));E=M.copy()
    for _ in range(12):E-=(E-c0*np.sin(E)+s0*(1-np.cos(E))-M)/(1-c0*np.cos(E)+s0*np.sin(E))
    s=np.sin(E);c=1-np.cos(E);assert abs(E-c0*s+s0*c-M).max()<1e-13
    X=(1-a/r*c)[:,None]*x+((M-E+s)/n)[:,None]*v
    R1=np.sqrt((X*X).sum(1))
    V=(-np.sqrt(mu*a)*s/(r*R1))[:,None]*x+(1-a/R1*c)[:,None]*v
    return np.column_stack([X,V])
def control(j,epochs):
    p=base[j]-cm;block=initial(j);out=np.empty((len(epochs),6,4))
    out[:,0]=two_body(p,epochs)
    for ix,vec0 in enumerate(block[1:],1):
        out[:,ix]=two_body(p+1j*1e-23*vec0,epochs).imag/1e-23
    if epochs[0]==0:out[0]=block;out[0,0]=p
    return out
def local(j,edge,model,eta):
    n=128000
    with np.load(U/f'codex/data/base_{n}.npz') as z:x=z['edges'][edge,j].copy()
    p=initial(j);p[0]=x;bg=anchors[edge]
    def fun(x):
        p[0]=x;out=np.empty_like(p)
        assert L.sample(address(p),address(bg),model,eta,address(out))==0
        return out/units
    values=fun(x);J=values[1:5].T;errs=[]
    for width in (3e-5,3e-6,3e-7):
        est=np.stack([(fun(x-2*u)[0]-8*fun(x-u)[0]+8*fun(x+u)[0]-fun(x+2*u)[0])/(12*width) for u in np.diag(units)*width],axis=1)
        errs.append(np.linalg.norm(est-J)/np.linalg.norm(J))
    sym=np.kron([[0.,1.],[-1.,0.]],np.eye(2))
    return dict(center=j,edge=1720+edge,model=model,fraction=eta,wide=errs[0],middle=errs[1],small=errs[2],best=min(errs),ham=np.linalg.norm(J.T@sym+sym@J))
def pilot():
    print(platform.platform(),platform.python_version(),scipy.__version__,np.__version__,pd.__version__,flush=True)
    for f in ['anchors.bin','finer.bin']:assert (ep[0]/f).read_bytes()[-192:]==(ep[1]/f).read_bytes()[:192]
    for folder,count in zip(ep,[336,528]):
        last=None
        for k,(s,n,step,fr,*truth)in enumerate(list(csv.reader((folder/'probes.csv').open()))[1:]):
            if s!=last:g=grid(int(s));last=s
            out=np.empty(12);L.probe(address(g),int(step),float(fr),int(n),address(out))
            assert same(out,np.array(list(map(float.fromhex,truth))))
        assert k+1==count;print(count,'exact',flush=True)
    x=save('local_check',[local(j,i,mo,f)for j,i,(mo,f)in product(range(4),[0,5,9,10,11,15,20],[(1,0.),(2,.5),(2,1.)])])
    assert x.best.max()<=1e-6
    g=grid(1720);ry=[]
    for n,model in product([96000,128000],['K','Y','Yminus10']):
        j=2;p=initial(j)
        if model=='K':p[0]-=cm
        m=256;dense,diag=segment(p,g,n,model,1720,m)
        ref=control(j,np.arange(1,m+1)/m)
        row=dict(model=model,n=n,elapsed=diag[-1])
        if model=='K':
            row['matrix']=np.linalg.norm((p[1:5]-ref[-1,1:5])/units)/np.linalg.norm(ref[-1,1:5]/units)
            row['nominal']=norm((p[0]-ref[-1,0])/units)
            assert row['matrix']<=1e-5
        if model=='Y':
            with np.load(U/f'codex/data/base_{n}.npz')as z:old=z['dense'][0,:,j,:]
            row['exact']=same(old,dense[:,0]);row['maxabs']=abs(old-dense[:,0]).max()
            assert row['maxabs']<1.e-8
        ry.append(row);print('pilot',row,flush=True)
    save('pilot',ry)
    print('PASSED',flush=True)
if __name__=='__main__':pilot()
