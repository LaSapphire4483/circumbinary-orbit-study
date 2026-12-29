"""Read immutable states and the official clock. No team scoring code is used."""
from pathlib import Path
import os,ctypes as ct,sys,csv,hashlib,numpy as np,pandas as pd
def path(v):return Path(os.environ[v])
P,Q,L,C,N,A,OLD,SRC14,EP12,EP15,CACHE12,CACHE15=map(path,'P Q L C N A OLD SRC14 EP12 EP15 CACHE12 CACHE15'.split())
def read(name):return pd.read_csv(name,keep_default_na=False,float_precision='round_trip')
def write(name,rows):
    t=pd.DataFrame(rows);t.to_csv(Q/(name+'.csv'),index=False);return t
def equal(a,b):return a.shape==b.shape and a.dtype==b.dtype and a.tobytes()==b.tobytes()
def load(name):return np.load(name,allow_pickle=False)
arms={'F':'full','X':'drop10','Y':'drop11','D':'both'}
spec={'F':(1382,4,32000),'X':(1421,4,32000),'Y':(1500,400,256),'D':(1500,400,256)}
grids=[96000,128000]
def runs():
    for a in arms:
        for side in 'CN':
            for n in grids:yield a,side,n
def a64(root,fine=False):return np.fromfile(root/('finer.bin' if fine else 'anchors.bin'),dtype='<f8').reshape(-1,3,4,2)
for fine in (False,True):
    a,b=a64(EP12,fine),a64(EP15,fine)
    assert len(a)==13001 and len(b)==26001 and equal(a[-1],b[0])
q=np.concatenate((a64(EP12)[::65,:,:,0],a64(EP15)[65::65,:,:,0]))
assert q.shape==(601,3,4)
H=15.496846586151104;P0=.3**1.5;mu=4*np.pi*np.pi
pre=load(C/'inputs/pre1230_own_p09.npz');post=load(C/'inputs/p2_p09_L20_w11_1000_tol13.npz')
assert equal(pre['states'][-1],post['states'][0])
history=np.concatenate([pre['states'][:1230],post['states'][:71]])
times=np.concatenate([pre['time'][:1230],post['time'][:71]])
assert equal(history[-1,:3],q[0]) and np.max(abs(times-H*np.arange(1301)))<1e-6
cells={int(f.split('.')[0]):h for root in (EP12,EP15)for h,f in [s.split()for s in (root/'cells.sha256').read_text().splitlines()]}
def grid(k):
    buf=np.fromfile((CACHE12 if k<1500 else CACHE15)/('%d.cells'%k),dtype='u1')
    assert len(buf)==22609920 and hashlib.sha256(buf).hexdigest()==cells[k]
    return buf
def get(a,side,n,old=False):
    arm=arms[a];s,l,m=(1300,200,64) if old else spec[a]
    if side=='N':
        root=OLD if old else N
        label='b' if old else ('b1' if s<1500 else 'b2')
        name='b14' if old else 'b15_'+label
        f=root/'data'/(label+'_states')/(name+'_'+arm+('_'if label=='b1'else '_rk8_kahan_')+str(n)+'.npz')
        z=load(f)
        x,y=z['planet_edges'],z['planet_dense']
        assert z['n_steps_seg']==n and str(z['arm'])==arm
        assert np.all(z['seg_steps']==n) and len(z['seg_steps'])==l and not z['seg_guards'].any() and not z['seg_reasons'].any()
        assert (z['dw10'],z['dw11'])==(-int(a in 'XD'),-int(a in 'YD'))
        if label!='b1':assert z['stop_seg']==s+l and z['total_steps']==n*l and not z['timeout'] and not z['total_guards']
        else:assert z['start_seg']==s and z['n_segs']==l and z['samples_per_seg']==m
    else:
        f=(SRC14 if old else C)/'data'/f'{arm}_{n}.npz';z=load(f)
        assert z['n']==n and not z['timeout']
        assert np.all(z['records'][:,0]==n) and not z['records'][:,1].any() and len(z['records'])==l
        assert list(z['back'])==[cells[k]for k in range(s,s+l)]
        x,y=z['state'],z['dense']
        if old:
            assert z['end']==1500 and not x[:,:,1].any() and not y[:,:,:,1].any()
            x,y=x[:,:,0].copy(),y[:,:,:,0].copy()
        else:assert z['start']==s and z['stop']==s+l and z['rate']==m and str(z['arm'])==arm
    assert x.shape==(l+1,4) and y.shape==(l,m,4) and equal(y[:,-1],x[1:])
    assert np.isfinite(y).all() and np.isfinite(x).all()
    if old:assert equal(x[0],history[-1,3])
    return x,y
ck=ct.CDLL(str(L/'ck.so'));nk=ct.CDLL(str(L/'nk.so'))
p=ct.c_void_p;ii=ct.c_int;dd=ct.c_double
for f in (ck.probe12,nk.probe_ep_double):
    f.argtypes=[p,ii,dd,ii,p];f.restype=None
ck.interior15.argtypes=[p,ii,p];ck.interior15.restype=None
ck.velocity15.argtypes=[p,p,ii,ii,p];ck.velocity15.restype=ii
def addr(x):
    assert x.flags.c_contiguous;return x.ctypes.data
def background(s,l,m):
    file=L/f'bg{s}.npy'
    if file.exists():return np.load(file,allow_pickle=False)
    b=np.empty((l,m,3,4))
    for j in range(l):
        g=grid(s+j)
        ck.interior15(addr(g),m,addr(b[j]));b[j,-1]=q[s+j+1-1300]
    ret=np.concatenate((q[s-1300:s-1299],b.reshape(-1,3,4)))
    assert np.isfinite(ret).all() and equal(ret[::m],q[s-1300:s-1299+l])
    np.save(file,ret);return ret
def physical(x,b,a,t):
    if a=='F':return x.copy()
    v=np.empty_like(x)
    assert ck.velocity15(addr(x),addr(b),'FXYD'.index(a),len(x),addr(v))==0
    early=t<1301
    alpha=(1-np.cos(np.pi*np.clip(10*(t[early]-1300-.45),0,1)))/2
    v[early]=x[early]+alpha[:,None]*(v[early]-x[early])
    return v
def el(x,g):
    z=x[:,0]+1j*x[:,1];v=x[:,2]+1j*x[:,3]
    rad=abs(z);dot=(z.conj()*v).real
    a=1/(2/rad-abs(v)**2/g)
    ev=((abs(v)**2-g/rad)*z-v*dot)/g
    ss=dot/np.sqrt(g*a)
    M=np.angle(1-rad/a+1j*ss)-ss
    return abs(ev),np.angle(ev),M,a,(z.conj()*v).imag
def obs(x,b):
    center=.5*(b[:,0]+b[:,1]);e,w,M,axis,h=el(x-center,mu)
    eo,wo,Mo,_,_=el(b[:,2]-center,1.03*mu)
    assert min(e)>1.e-9
    circ=eo<1.e-12
    if circ.any():
        ob=b[circ,2]-center[circ];wo[circ]=np.arctan2(ob[:,1],ob[:,0]);Mo[circ]=0.
    raw=2*(w-wo-Mo)
    return raw,e,axis,h
def unwrap(r,offset):
    u=np.unwrap(r)
    return offset+np.rad2deg(u-u[0])
prev=np.rad2deg(np.unwrap(obs(history[:,3],history[:,:3])[0]))
prev-=np.median(prev[(times>=6000)&(times<=12000)])
assert max(abs(prev[times>6000]))<180
