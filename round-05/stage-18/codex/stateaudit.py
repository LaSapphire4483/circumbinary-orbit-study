"""Read every trajectory in the fixed plan. No integration. Descriptive phase diagnostics."""
from experiment import *
def norm(x):return np.linalg.norm(x,axis=-1)
def rms(x):return float(np.sqrt(np.mean(x*x)))
def udeg(x):return np.rad2deg(np.arctan2(np.sin(x),np.cos(x)))
def bg20(so):
    b=np.empty((20,256,3,4))
    for j in range(20):
        g=grid(1720+j)
        so.interior15(g.ctypes.data,256,addr(b[j]))
        b[j,-1]=q[421+j]
    y=np.concatenate((q[420:421],b.reshape(-1,3,4)))
    assert bits(y[::256],q[420:441])
    return y
def readall():
    traj={};records={};info={}
    for phase,n,label,ids,nums in jobs:
        with load(file(n,label))as z:
            x=z['edges'];y=z['dense'];r=z['stats']
            assert list(z['ids'])==ids and list(z['rows'])==list(nums) and z['phase']==phase and int(z['n'])==n
            assert not z['timeout'] and list(z['blocks'])==[hashes[u]for u in range(1720,1740)]
            assert x.shape==(21,4,4) and y.shape==(20,256,4,4) and bits(x[1:],y[:,-1]) and bits(x[0],states[nums])
            assert np.isfinite(y).all() and (r[:,:,0]==n).all() and not r[:,:,1].any() and r[:,:,2].max()<=.44
            w=np.concatenate([x[:1],y.reshape((-1,4,4))])
            for j,num in enumerate(nums):
                assert (n,num)not in traj
                traj[n,num]=w[:,j].copy()
                records[n,num]=dict(id=ids[j],phase=phase,n=n,row=num,steps=int(r[:,j,0].sum()),guards=int(r[:,j,1].sum()),timeout=bool(z['timeout']),max_stage_e=max(r[:,j,2]))
    assert len(traj)==264 and sum(b['steps']for b in records.values())==591360000
    return traj,records
def audit():
    old_control()
    so=library();b=bg20(so);c=b[:,:2].mean(axis=1);sep=norm(b[:,0,:2]-b[:,1,:2])
    # Compare on the same median-centred phase origin as the archive.
    start,past=history()
    origin=angle(start[None,:],q[:1])[0][0]-np.deg2rad(past[-1])
    print('Common phase origin mod 360',udeg(origin))
    tr,counts=readall();rr={};ss=[];basecheck=[];orb=[]
    old=pd.read_csv(prev/'edges.csv',float_precision='round_trip')
    orig=pd.read_csv(prev/'clocks.csv',float_precision='round_trip')
    pmap=paths.set_index('id')
    for (n,num),z in tr.items():
        item=counts[n,num];m=pmap.loc[item['id']]
        s=z-c
        a,k,l,h,sn=el(s,mu);e=np.hypot(k,l)
        E=np.arctan2(sn,1-norm(s[:,:2])/a);lam=np.arctan2(l,k)+E-sn
        y=angle(z,b)[0];u=angle(vstate(so,z,b,'Y'),b)[0]
        ratio=sep/(2*a)
        assert (h>0).all()and ((0<a)&(a<5)).all() and (e<=.44).all() and (ratio<=.21).all()
        assert np.isfinite(u).all() and np.isfinite(y).all()
        ss.append(dict(**item,center=m.center,direction=m.direction,power=m.power,sign=m.sign,from_edge=1720,cutoff=1740,samples=len(z),min_h=min(h),e_max=max(e),a_min=min(a),a_max=max(a),sep_ratio=max(ratio)))
        rr[n,num]=(a,k,l,lam,np.unwrap(y),np.unwrap(u))
        if m.direction!='base':continue
        tag=f'{m.seed}_1720_{m.source}_base_{n}'
        ref=old[(old.id==tag)&(old.t<=1740)].sort_values('t')
        assert len(ref)==21
        for k0,raw in [('canonical',y),('velocity',u)]:
            target=ref[k0].values
            assert abs(udeg(raw[0]-origin-np.deg2rad(target[0])))<1e-6
            dense=unwrap(raw,target[0]);edge=unwrap(raw[::256],target[0])
            err=max(abs(edge-target))
            assert err<1e-7 and max(abs(dense[::256]-edge))<1e-7
            oldrow=orig[(orig.id==tag)&(orig.clock==k0)].iloc[0]
            assert oldrow.censored and oldrow.peak_history<180
            for samp in [1,64,256]:
                tmp=unwrap(raw[::256//samp],target[0])
                assert max(abs(tmp[::samp]-edge))<1e-7
                dev=np.flatnonzero(abs(tmp)>180)
                basecheck.append(dict(**item,history_id=tag,obs=k0,cadence=samp,peak=max(abs(tmp)),at=1720+abs(tmp).argmax()/samp,last=tmp[-1],first=1720+dev[0]/samp if len(dev) else -1,censored=not len(dev),archive_boundary_residual=err,archive_history_peak=oldrow.peak_history))
    for r in targets.itertuples():
        for n in G:
            zl,zh=[rr[n,k//32]for k in (r.minus,r.plus)]
            a,x,y,l,c,v=[hi-lo for hi,lo in zip(zh,zl)]
            can=np.rad2deg(c)-360*np.rint(c[0]/(2*np.pi));vel=np.rad2deg(v)-360*np.rint(v[0]/(2*np.pi))
            short=udeg(l);ev=np.hypot(x,y)
            assert abs(a[0]-r.actual_da)<1e-14
            key=dict(center=r.center,seed=r.seed,source=r.source,direction=r.direction,power=r.power,n=n)
            for j in range(21):
                i=256*j
                orb.append(dict(**key,t=1720+j,da=a[i],dex=x[i],dey=y[i],devec=ev[i],longitude=short[i],canonical=can[i],velocity=vel[i]))
            orb.append(dict(**key,t='rms',da=rms(a[1:]),dex=rms(x[1:]),dey=rms(y[1:]),devec=rms(ev[1:]),longitude=rms(short[1:]),canonical=rms(can[1:]),velocity=rms(vel[1:])))
    tab('observables',orb);a=tab('controls',basecheck)
    m=tab('runs',ss)
    print('states',sum(m.samples),'steps',sum(m.steps),'guards',sum(m.guards),'baseline checks',len(a),'max residual',a.archive_boundary_residual.max())
    assert a.censored.all()
if __name__=='__main__':audit()
