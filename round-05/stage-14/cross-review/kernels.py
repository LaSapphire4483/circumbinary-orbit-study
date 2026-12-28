"""Post-seal build, probes and local cross-checks. No writes to the source trees."""
from origin import *
import csv, sys, ctypes as ct, numpy as np, pandas as pd, tempfile, shutil, time
tmp=D/'tmp'
H=15.496846586151104
mu=4*np.pi**2
ns=(96000,128000);arms=('full','drop10','drop11','both')
bits={a:(int(a in ('drop10','both')),int(a in ('drop11','both')))for a in arms}
def load(p):return np.load(p,allow_pickle=False)
def equal(a,b):return a.shape==b.shape and a.dtype==b.dtype and a.tobytes()==b.tobytes()
ar=np.fromfile(P/'anchors.bin',dtype='<f8').reshape(-1,3,4,2)[...,0]
bd=np.ascontiguousarray(ar[::65])
inner=np.ascontiguousarray(ar[65*np.arange(200)[:,None]+np.arange(2,66)])
assert equal(inner[:,-1],bd[1:])
f,g='pre1230_own_p09.npz','p2_p09_L20_w11_1000_tol13.npz'
def gethistory(root):
    pre,post=load(root/f),load(root/g)
    assert equal(pre['states'][-1],post['states'][0])
    return np.concatenate((pre['states'][:-1],post['states'][:71])),np.r_[pre['time'][:-1],post['time'][:71]]
hist,times=gethistory(C/'inputs')
for root in (O/'codex/inputs',):
    pair=gethistory(root)
    assert equal(hist,pair[0]) and equal(times,pair[1])
p7=load(S.parent/'stage-7/neon/data/p2_states'/f);p8=load(S.parent/'stage-8/neon/data/p2_states'/g)
assert equal(p7['states'],hist[:1231]) and equal(p7['time'],times[:1231])
assert equal(p8['states'][70],hist[1300])
assert max(abs(times-H*np.arange(1301)))<1e-7 and equal(bd[0],hist[-1,:3])
start=np.ascontiguousarray(hist[-1,3])
real=ct.c_double;ptr=ct.c_void_p;integer=ct.c_int
class State(ct.Structure):_fields_=[(a,real) for a in 'xyuv']
def lib(team):
    so=ct.CDLL(str(tmp/(team+'.so')))
    if team=='N':
        so.eval_harm_s14b_d.argtypes=[real]*6+[integer,real]+[ptr]*4
        so.eval_harm_s14b_d.restype=None
        so.eval_rhs_s14b_d.argtypes=[ptr,ptr,real,real,ptr,ptr];so.eval_rhs_s14b_d.restype=None
    else:
        so.field.argtypes=[State,real,real,integer,integer,ptr];so.field.restype=real
        so.stage14_rhs.argtypes=[ptr,ptr,real,integer,ptr];so.stage14_rhs.restype=integer
        so.envelope.argtypes=[real,real,ptr,ptr,integer,integer];so.envelope.restype=real
    return so
def compile_test():
    compiler=sp.check_output(['gcc','--version'],text=True).splitlines()[0]
    print(compiler,'initial state hash',sha(hist[1300].tobytes()),sha(start.tobytes()))
    for name,src,options in [('N',N/'src/factorial_rk8_s14b.c',[]),('C',C/'src/factor.c',['-DPAIR=0']),('C1',C/'src/factor.c',['-DPAIR=1'])]:
        sp.run(['sh',P/'compile.sh','-I',P,'-fPIC','-shared',*options,src,'-o',tmp/(name+'.so')],check=True)
        so=lib(name)
        fn=so.probe_ep_double if name=='N' else so.probe12
        fn.argtypes=[ptr,integer,real,integer,ptr];fn.restype=None
        last=None;count=0
        for seg,n,i,fr,*vs in list(csv.reader((P/'probes.csv').open()))[1:]:
            if seg!=last:grid=np.fromfile(cache/(seg+'.cells'),dtype='u1');last=seg
            out=np.zeros(12)
            fn(grid.ctypes.data,int(i),float(fr),int(n),out.ctypes.data)
            assert equal(out,np.array([float.fromhex(v)for v in vs]))
            count+=12
        assert count==4032;print(name,'exact binary64 probes',count)
def nfield(so,q,sep,beta,k):
    h=np.empty(7);a=h.ctypes.data
    so.eval_harm_s14b_d(*q,sep,beta,k,-1.,a,a+8,a+16,a+24)
    return h[0],np.r_[h[5:],-h[3:5]],h[1],h[2]
def cfield(so,q,sep,beta,k):
    w=State()
    v=so.field(State(*q),sep*sep,beta,k,20,ct.byref(w))
    return v,np.array([w.x,w.y,w.u,w.v])
def rhs(so,team,x,b,mask,w):
    q=np.ascontiguousarray(x);bg=np.ascontiguousarray(b);out=np.zeros(4)
    if team=='C':assert so.stage14_rhs(q.ctypes.data,bg.ctypes.data,w,mask,out.ctypes.data)
    else:
        reason=integer()
        so.eval_rhs_s14b_d(bg.ctypes.data,q.ctypes.data,-w*(mask&1),-w*((mask>>1)&1),out.ctypes.data,ct.byref(reason))
        assert reason.value==0
    return out
def check_fields():
    cn,nn=lib('C'),lib('N')
    out=[]
    for i in [0,1,7,34,50,80,83,100,150,200]:
        b=bd[i]; x=load(C/'data/full_128000.npz')['state'][i,:,0]
        q=x-b[:2].mean(axis=0)
        dx,dy=b[1,:2]-b[0,:2];sep=np.hypot(dx,dy);beta=np.arctan2(dy,dx)
        for k in [10,11]:
            v,w=cfield(cn,q,sep,beta,k)
            y,u,amp,angle=nfield(nn,q,sep,beta,k)
            err=np.linalg.norm(w-u)/np.linalg.norm(w)
            for fun,so,vec,name in ((cfield,cn,w,'C'),(nfield,nn,u,'N')):
                def fd(h):
                    grad=np.array([(fun(so,q+t,sep,beta,k)[0]-fun(so,q-t,sep,beta,k)[0])/(2*h) for t in np.eye(4)*h])
                    return np.linalg.norm(np.r_[grad[2:],-grad[:2]]-vec)/np.linalg.norm(vec)
                best=min(fd(h) for h in [1e-5,1e-6,1e-7,1e-8])
                out.append(dict(edge=i+1300,k=k,team=name,field_relative_gap=err,H_absolute_gap=abs(v-y),best_fd=best))
                assert err<1e-6 and best<1e-5
    df=pd.DataFrame(out)
    df.to_csv(A/'gradient.csv',index=False)
    print('sampled gradients',df[['field_relative_gap','H_absolute_gap','best_fd']].max().to_dict())
    rows=[]
    for i in range(201):
        b=bd[i];x=load(C/'data/drop10_128000.npz')['state'][i,:,0]
        fields=[]
        for so,name in [(cn,'C'),(nn,'N')]:
            F=[rhs(so,name,x,b,m,.54) for m in range(4)]
            assert equal(rhs(so,name,x,b,3,0.),F[0])
            fields.append(np.array(F))
            assert max(abs(F[3]-F[1]-F[2]+F[0]))<2e-12
        rows.append(np.max(abs(fields[1]-fields[0])))
    print('201 shared states × 4 common fields, max abs gap',max(rows))
def replay():
    out=[];m=2
    with tempfile.TemporaryDirectory(dir=tmp) as directory:
        p=Path(directory);shutil.copytree(C/'src',p/'src');shutil.copytree(C/'inputs',p/'inputs')
        shutil.copy(C/'run.py',p)
        os.environ.update(EP12=str(P),CACHE12=str(cache))
        sys.path.insert(0,directory);os.chdir(directory)
        import run
        run.compile_all()
        for n in ns:
            for group in (0,1):
                q,d,r=run.run((n,group,m,time.monotonic()+90,False))
                for j,a in enumerate([('full','both'),('drop10','drop11')][group]):
                    z=load(C/'data'/f'{a}_{n}.npz')
                    out.append(compare('C',a,n,q[:,j],d[:,:,j],z['state'][:m+1,:,0],z['dense'][:m,:,:,0]))
                    assert (r[:,j,0]==n).all() and not r[:,j,1].any()
        os.chdir(A)
    nn=lib('N');fn=nn.run_factorial_rk8_s14b
    fn.argtypes=[ct.c_char_p,ptr,integer,integer,real,real,integer,integer,integer]+[ptr]*9;fn.restype=integer
    for n in ns:
        for arm in arms:
            x,y=bits[arm]
            q=np.empty((m+1,4));d=np.empty((m,64,4));guards=np.empty(m,'i8');reasons=np.empty(m,'i4');steps=np.empty(m,'i8')
            sums=[np.zeros(1,x)for x in ('i4','i8','i4','i8')]
            assert fn(str(cache).encode(),start.ctypes.data,m,n,-x,-y,9*n//20,n//10,64,*[b.ctypes.data for b in [q,d,guards,reasons,steps,*sums]])==0
            assert not guards.any() and not reasons.any() and (steps==n).all() and [j[0] for j in sums]==[m,0,0,n*m]
            z=load(N/'data/b_states'/f'b14_{arm}_rk8_kahan_{n}.npz')
            out.append(compare('N',arm,n,q,d,z['planet_edges'][:m+1],z['planet_dense'][:m]))
    df=pd.DataFrame(out);df.to_csv(A/'replay.csv',index=False)
    print('two-leg post-seal replays',df.groupby('team').agg({'edges_exact':'sum','samples_exact':'sum','max_abs_gap':'max'}))
def compare(team,a,n,x,y,xx,yy):
    i=np.where(np.any(y!=yy,axis=2).ravel())[0]
    return dict(team=team,arm=a,n=n,edges_exact=equal(x,xx),samples_exact=equal(y,yy),first_different_sample=int(i[0]+1) if i.size else -1,max_abs_gap=np.max(abs(y-yy)))
if __name__=='__main__':compile_test();check_fields();replay()
