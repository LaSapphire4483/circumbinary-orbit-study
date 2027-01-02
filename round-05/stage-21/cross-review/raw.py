"""Reconstruct all usable common observations, starting from actual state, STM and independent columns."""
from engine import *
import math
N,P,J,T=[Path(os.environ[k])for k in ('N','P','J','T')]
starts={r.id:r for r in read(J/'starts.csv').itertuples()}
src=np.fromfile(J/'starts.bin','<f8').reshape(16,4,4)
def get(k):return src[int(starts[k].offset)//128]
plan=read(J/'plan.csv')
pr={r.run:r for r in read(P/'runs.csv').itertuples()}
nr={r.run:r for r in read(N/'data/b_reuse_manifest.csv').itertuples()}
ns={r.run:r for r in read(N/'data/b_variational_quality.csv').itertuples()}
old={r.run:r for r in read(N/'data/b_mandatory_s20_replay_cmp.csv').itertuples()}
assert set(plan.run)==set(pr)==set(ns) and len(plan)==136 and len(nr)==20 and set(nr)==set(plan[plan.allow_s20_reuse==1].run)
assert {p.stem for p in (N/'data/runs').glob('*.npz')}==set(pr)-set(nr)
assert {p.stem for p in (P/'raw').glob('*.npz')}==set(pr)-set(nr)
for key,row in starts.items():
    x=get(key);z,n,t,v=x;alpha=float.fromhex(row.alpha_hex)
    assert sha(x.tobytes())==row.sha256 and same(x,np.array([vec(row,c)for c in ('z','n','t','v')]))
    assert max(abs(norm(x[1:])-1))<2e-14 and abs(t@n)<2e-14 and norm(v-n*alpha-t*math.sqrt(1-alpha**2))<2e-14
    if row.phase=='ref':assert same(z,base[row.center]) and same(v,v0[row.center]) and alpha==centres.alpha[row.center]
def key(i,n,a):return f'{i}_{n}_{a}'
def readraw(team,i,n,a,arch=False):
    k=key(i,n,a);y,normal,t,v=get(i);p=pr[k];q=ns[k]
    assert p.id==i==q.id and n==p.n==q.n and a==p.arm==q.arm and p.executed==int(k not in nr)
    if team=='N':
        if arch or k in nr:
            h=(nr if k in nr else old)[k]
            f=R/h.s20_file
            assert f.is_relative_to(T/'neon')and '..'not in f.parts and sha(f.read_bytes())==h.s20_sha256
        else:f=N/'data/runs'/f'{k}.npz'
        if not arch:assert sha(f.read_bytes())==q.file_sha256
        with np.load(f)as d:
            c=int(d['completed_segs']);count=int(d['total_steps']);guard=int(d['guard_reason'])
            if not arch:
                assert (q.completed_segs,q.total_steps,q.guard_reason)==(c,count,guard)
                if k not in nr:
                    assert d['run']==k and d['n']==n and d['alpha_hex']==starts[i].alpha_hex and d['start_sha256']==starts[i].sha256
                    assert int(d['sched_mode'])=={'early':1,'late':2}.get(a,0)
                    assert float(d['lam'])==(int(a[1:])/32 if a.startswith('r')else 1.)
            else:assert c==20
            out=[]
            for b in ['y','M','xi']:
                e=d[b+'_edges'][:c+1];u=d[b+'_dense'][:c];assert same(e[1:],u[:,-1])
                out.append(np.concatenate([e[:1],u.reshape(-1,*e.shape[1:])]))
    else:
        st=np.vstack((y,np.diag(units),v*units))
        if arch or k in nr:
            f=R/p.path
            assert '..'not in f.parts and f.is_relative_to(F)and sha(f.read_bytes())==p.file_hash
            assert sha((R/p.s20).read_bytes())==p.sha20
            with np.load(f)as d:
                if 'half'in d:assert same(st,d['initial'][48:72].reshape(6,4));u=d['half'].reshape(20,256,6,4)
                else:assert same(st,d['initial']);u=d['samples']
        else:
            with np.load(P/'raw'/f'{k}.npz')as d:
                assert same(st,d['start'])and d['job']==k
                u=d['samples'];assert int(d['audit'][:,4].sum())==p.steps
        c=len(u);count=p.steps;guard=p.rc
        assert sha(u.tobytes())==p.sample_hash and p.stopped==1720+c
        h=np.concatenate([st[None],u.reshape(-1,6,4)])
        out=[h[:,0],(h[:,1:5]/units).transpose(0,2,1),h[:,5]/units]
    assert (guard and c<20 and c*n<=count<(c+1)*n)or(not guard and c==20 and count==c*n)
    assert same(out[0][0],y) and same(out[1][0],np.eye(4))and norm(out[2][0]-v)<1e-15
    assert all(np.isfinite(x).all()and len(x)==1+c*256 for x in out)
    return out
W={str(k):slice((k-1720)*256,(k-1720)*256+1) for k in range(1720,1741)}
W.update(late=slice(15*256+1,5121),full=slice(1,5121))
four=['1740','late','1730','full']
def size(x):return np.linalg.norm(x.ravel())
def rms(x):return size(x)/np.sqrt(len(x))
def rel(x,y):return size(x-y)/max(size(y),1e-300)
def score(i,data,team,a,n,bg):
    y,M,D=data;h=len(y);d=y-bg[:h,:2].mean(1);x,p=d[:,:2],d[:,2:]
    inv=2/norm(x)-norm(p)**2/mu
    ecc=np.hypot(1-norm(x)*inv,np.sum(x*p,axis=1)*np.sqrt(inv/mu))
    sep=.5*norm(bg[:h,0,:2]-bg[:h,1,:2])*inv;mom=x[:,0]*p[:,1]-x[:,1]*p[:,0]
    assert (mom>0).all()and inv.min()>.2 and ecc.max()<=.44 and sep.max()<=.21
    tag=dict(team=team,id=i,n=n,arm=a,run=key(i,n,a));j=starts[i].center
    z,b,t,v=get(i);vold=get('j%d_ref'%j)[-1]
    alpha=float.fromhex(starts[i].alpha_hex)
    sym=np.kron([[0.,1.],[-1.,0.]],np.eye(2));defect=np.linalg.norm(M.transpose(0,2,1)@sym@M-sym,axis=(1,2));cond=np.linalg.cond(M)
    delta=norm(D-M@v)/norm(D)
    qc.append(dict(**tag,stop=1720+(h-1)//256,emax=ecc.max(),sep_max=sep.max(),amin=1/inv.max(),amax=1/inv.min(),hmin=mom.min(),cond=cond.max(),sym=defect.max(),sym_last=defect[-1],D_col=delta.max(),col_edges=delta[::256].max(),init_v_error=norm(D[0]-v)))
    ph=np.c_[p/units[2],-x/units[0]/norm(x/units[0])[:,None]**3]
    ph/=norm(ph)[:,None]
    def length(s):return np.sqrt(np.sum(s*s,dtype=np.longdouble))
    for frame in ['carry','fixed']:
        # Extended precision post-processing on the stored binary64 columns
        ma=M.astype(np.longdouble);aa=np.longdouble(alpha)if frame=='carry'else np.sum(vold.astype(np.longdouble)*b)
        A=ma@(t*np.sqrt(1-aa**2,dtype=np.longdouble))if frame=='carry'else ma@(vold.astype(np.longdouble)-aa*b.astype(np.longdouble))
        B=(ma@b)*aa
        target=ma@(v if frame=='carry'else vold)
        direct=D.astype(np.longdouble)if frame=='carry'else target
        for window,sl in W.items():
            if sl.stop>h:continue
            L,R,Z=A[sl],B[sl],direct[sl];l,r,g=map(length,(L,R,Z));scale=np.sqrt(len(L))
            assert min(l,r,g)>1e-12
            angle=length(L/l+R/r)/2;theta=np.rad2deg(2*np.arcsin(min(1,angle)))
            q=np.log(l)-np.log(r);fr=length(L+R)/(l+r)
            proj=lambda u,f:np.sum(np.sum(ph[sl]*u,axis=1)**2)/(f*f)
            pa,pb=proj(L,l),proj(R,r);t2=np.tanh(q*.5)**2;a2=angle**2*(1-t2)
            assert abs(fr**2-t2-a2)<1e-13
            metrics.append(dict(**tag,window=window,frame=frame,la=float(l/scale),lb=float(r/scale),q=float(q),rho=float(fr),G=float(g/scale),dev=float(theta),pA=float(pa),pB=float(pb),length_sq=float(t2),angle_sq=float(a2),near=bool(fr<=.02),phase_ok=bool(min(pa,pb)>=.9),col=float(length(Z-target[sl])/g),col_abs=float(length(Z-target[sl])/scale),recon=float(length(Z-L-R)/g)))
def main():
    bg=bg256();ex=[];comp=[];trace=[]
    for (i,a),group in plan.groupby(['id','arm']):
        b={}
        for team,n in product(['C','N'],[96000,128000]):
            data=readraw(team,i,n,a);b[team,n]=data
            score(i,data,team,a,n,bg)
            if key(i,n,a)in old or a in ('early','late'):
                oldarm={'early':'r32','late':'r00'}.get(a,a);w=readraw(team,i,n,oldarm,True);K=5121 if a=='r16' else 2561
                ex.append(dict(team=team,id=i,n=n,arm=a,compared=oldarm,points=K,exact=all(same(x[:K],y[:K])for x,y in zip(data,w)),dy=abs(data[0][:K]-w[0][:K]).max(),dM=abs(data[1][:K]-w[1][:K]).max(),dD=abs(data[2][:K]-w[2][:K]).max(),Drel=rel(data[2][1:K],w[2][1:K])))
        for k1,k2,nm in [(('C',96000),('C',128000),'C'),(('N',96000),('N',128000),'N'),(('N',96000),('C',96000),'96000'),(('N',128000),('C',128000),'128000')]:
            y,m,d=b[k1];x,l,z=b[k2];h=min(len(y),len(x));ctag=dict(id=i,arm=a,comparison=nm,stop=1720+(h-1)//256)
            relp=norm(d[:h]-z[:h])/norm(z[:h]);absp=norm((x[:h]-y[:h])/units)
            def first(t,v):
                f=np.where(t>v)[0];return 1720+f[0]/256 if len(f)else np.nan
            trace.append(dict(**ctag,peakD=relp.max(),peakAbs=absp.max(),D1pct=first(relp,.01),D10pct=first(relp,.10),state1e6=first(absp,1e-6),state01=first(absp,.1)))
            for w,s in W.items():
                if s.stop<=h:comp.append(dict(**ctag,window=w,Drel=rel(d[s],z[s]),Dabs=rms(d[s]-z[s]),Mrel=rel(m[s],l[s]),state=rms((x[s]-y[s])/units)))
    save('B_raw',metrics);save('B_quality',qc);save('B_repeat',ex);save('B_distances',comp);save('B_peaks',trace)
    print(len(metrics),len(qc),len(ex),len(comp),len(trace))
if __name__=='__main__':
    metrics=[];qc=[];main()
