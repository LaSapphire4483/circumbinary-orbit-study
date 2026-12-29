"""Post-seal common observer, independently sampled clocks and transition brackets."""
from base import *
def crossings(x):
    outside=abs(x)>180
    return np.where(np.diff(np.r_[False,outside].astype(int))==1)[0],np.where(np.diff(np.r_[False,outside].astype(int))==-1)[0]
def measure(t,z,key,events,visits):
    out,back=crossings(z)
    assert abs(z[0])<=180 and len(out)==len(back)+(abs(z[-1])>180)
    def tr(i,kind):
        events.append(dict(**key,kind=kind,left=t[i-1],right=t[i],pre=z[i-1],post=z[i],side=int(np.sign(z[i-1] if kind=='return' else z[i]))))
    for j,i in enumerate(out):
        tr(i,'reexit' if j else 'first')
        if j<len(back):tr(back[j],'return')
    dur=[]
    for j,i in enumerate(back):
        k=out[j+1] if j+1<len(out) else len(z)
        assert k>i and (k==len(z) or abs(z[k])>180)
        dur.append(dict(**key,visit=j+1,back=t[i],exit=t[k] if k<len(z) else -1,lower_days=(t[k-1]-t[i])*H*365.25,
          nominal_days=(t[min(k,len(z)-1)]-t[i])*H*365.25,upper_days=(t[k]-t[i-1])*H*365.25 if k<len(z) else np.inf,
          points=k-i,depth=180-min(abs(z[i:k]))))
    visits.extend(dur)
    def mx(name):return max([d[name]for d in dur],default=0)
    def tm(ix,j,off=0):return t[ix[j]+off] if len(ix) else -1.
    return dict(**key,cut=t[-1],first=tm(out,0),first_before=tm(out,0,-1),last=tm(out,-1),last_before=tm(out,-1,-1),sign=int(np.sign(z[out[0]])) if len(out) else 0,
        returns=len(back),exits=len(out),lo_days=mx('lower_days'),nominal_days=mx('nominal_days'),hi_days=mx('upper_days'),depth=mx('depth'),
        near_deg=min(abs(abs(z)-180)),peak_deg=max(abs(z)),peak_t=t[np.argmax(abs(z))],end_deg=z[-1],max_jump=max(abs(np.diff(z))))
def smooth(x,w):
    if w==1:return x
    s=np.r_[np.longdouble(0),np.cumsum(x,dtype=np.longdouble)]
    return np.asarray((s[w:]-s[:-w])/w,float)
def checksafe(x,b,raw):
    _,e,axis,h=raw
    ratio=np.linalg.norm(b[:,1,:2]-b[:,0,:2],axis=1)/(2*axis)
    assert np.isfinite(x).all() and h.min()>0 and min(axis)>0 and max(axis)<5 and max(e)<=.44 and ratio.max()<=.21
    return dict(e_min=min(e),e_max=max(e),a_min=min(axis),a_max=max(axis),min_h=min(h),max_sep_ratio=ratio.max())
def armdata(a,side,n,old=True):
    s,l,m=(1300,200,64) if old else spec[a]
    state,dense=get(a,side,n,old)
    t=s+np.arange(l*m+1)/m
    x=np.vstack((state[0],dense.reshape(-1,4)))
    b=background(s,l,m)
    assert equal(x[::m],state)
    phys=physical(x,b,a,t)
    co=obs(x,b)
    return t,x,co,obs(phys,b),checksafe(x,b,co)
def recalc_old():
    rows=[];ev=[];vi=[];peaks=[];ck=[];spots=[]
    ref=read(N/'data/a1_dense_cadence_audit.csv').set_index(['team','arm','n_steps_seg','channel','cadence_label'])
    err=read(N/'corrections/errata_table.csv').set_index(['arm','n_steps_seg'])
    for a,side,n in runs():
        t,x,co,ve,safe=armdata(a,side,n,True)
        val={}
        for tag,ab in [('canonical',co),('velocity',ve)]:
            r,e,axis,h=ab
            ed=unwrap(r[::64],prev[-1])
            val[tag]=ed
            for lab,ix in [('1_edge',np.arange(0,len(t),64)),('32_even',np.arange(0,len(t)-1,2)),('32_odd',np.arange(1,len(t),2)),('64_dense',np.arange(len(t))),('32_even_end',np.arange(0,len(t),2))]:
                start=prev[-1]+np.rad2deg(np.angle(np.exp(1j*(r[ix[0]]-r[0]))))
                y=unwrap(r[ix],start)
                sr=measure(t[ix],y,dict(arm=a,team=side,n=n,obs=tag,cadence=lab),ev,vi)
                if lab!='32_odd':
                    edges=ix%64==0
                    gap=max(abs(y[edges]-ed[ix[edges]//64]))
                    assert gap<1e-6
                    sr['boundary_diff']=gap
                if lab!='32_even_end':
                    original=ref.loc[side,arms[a],n,tag,lab]
                    out,back=crossings(y)
                    for what,idx in [('entries',out),('returns',back)]:
                        exp=np.fromstring(str(original[what]),sep=' ') if original[what]!='' else []
                        assert np.array_equal(t[ix][idx],exp),(sr,what,exp)
                    assert sr['returns']==original.n_returns and sr['sign']==original.sign and sr['cut']==original.last_obs
                    sr['peak_residual']=abs(sr['peak_deg']-original.peak_abs_deg)
                    assert sr['peak_residual']<1e-6 and abs(sr['end_deg']-original.end_deg)<1e-6
                    assert abs(sr['nominal_days']/(H*365.25)-original.max_return_dur_segs)<1e-8
                if lab=='64_dense' and a=='X':
                    for u in [1422.75,1422.765625,1422.78125,1423.03125,1423.046875,1423.0625]:
                        v=y[round((u-1300)*64)]
                        spots.append(dict(team=side,n=n,channel=tag,t=u,theta=v,outside=abs(v)>180))
                rows.append(sr)
        delta=abs(val['canonical']-val['velocity']);p=int(np.argmax(delta))
        peaks.append(dict(team=side,n=n,arm=a,edge=1300+p,delta=delta[p],peak=max(abs(val['canonical'])),margin=180-max(abs(val['canonical'])),**safe))
        if side=='N' and a!='F':
            row=err.loc[arms[a],n]
            assert abs(row.recomputed_max_abs_phys_minus_can_deg-delta[p])<1e-6 and row.edge_of_max==1300+p
        np.savez(L/f'old-{side}-{a}-{n}.npz',**val)
    for side in 'CN':
        d=abs(load(L/f'old-{side}-X-96000.npz')['canonical']-load(L/f'old-{side}-X-128000.npz')['canonical'])[:124]
        ck.append(dict(team=side,at1423=d[-1],peak=d.max(),at=1300+d.argmax()))
    y=write('A-cadence',rows);write('A-transitions',ev);write('A-durations',vi)
    write('A-peaks',peaks);write('A-checkpoint',ck);write('A-spots',spots)
    assert len(y)==160
    print('A',len(y),len(ev),len(vi),'peak residual',y.peak_residual.max())
    print(ck)
if __name__=='__main__':recalc_old()
