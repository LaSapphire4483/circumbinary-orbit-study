"""Stage 17 raw state and clock audit. No propagation. History starts at the pinned p09 archive."""
from integrate import rows,readinput,t as archive,batches
from orbit import *
def saved(r):
    with load(Path('data')/(r['id']+'.npz')) as z:
        assert all(str(z["plan_"+f])==v for f,v in r.items())
        start=int(r['start']);stop=int(z['stop']);m=stop-start;n=int(r['steps_per_segment'])
        state=z['state'];dense=z['dense'];stats=z['stats'];blocks=z['blocks']
        assert state.shape==(m+1,4) and dense.shape==(m,256,4) and stats.shape in [(m,3),(m+1,3)]
        assert list(blocks)==[hashes[i]for i in range(start,start+len(stats))]
        assert bits(state[0],readinput(r)) and bits(dense[:,-1],state[1:]) and np.isfinite(state).all() and np.isfinite(dense).all()
        assert (stats[:m,0]==n).all() and not stats[:m,1].any()
        guard=int(stats[-1,1]) if m<len(stats) else 0
        assert int(stop==int(r['stop']))+int(bool(z['timeout']))+int(guard!=0)==1
        native=int(z['native_check'])
        if r['native_for']=='C':
            with load(archive/'codex/data'/('Y_'+r['seed']+'_128000.npz')) as oldf:
                control=[bits(oldf[label][start-1500:],arr) for label,arr in [('state',state),('dense',dense),('stats',stats)]]
                assert native==int(all(control))
        else:control=[-1]*3;assert native==-1
        key=dict(id=r['id'],study=r['study'],seed=r['seed'],epoch=start,source=r['source'],n=n)
        info=dict(**key,stop=stop,timeout=bool(z['timeout']),guard=guard,failed_step=int(stats[-1,0]) if guard else -1,
            steps=int(stats[:m,0].sum()),stage_peak_e=max(stats[:m,2],default=0.),native=native,**dict(zip(('edge_bits','dense_bits','stat_bits'),map(int,control))))
        return key,info,state,dense
def oldpath(so,seed,source):
    # State at 1500 through the handoff, both raw and dense, in Stage 16.
    path=archive/('codex/data/Y_'+seed+'_128000.npz' if source=='C' else 'neon/data/b_states/b16_Y_'+seed+'_fut128000.npz')
    with load(path) as f:
        a,b=('state','dense') if source=='C' else ('planet_edges','planet_dense')
        y=f[a];d=f[b];assert bits(y[1:],d[:,-1]) and bits(y[0],read('Y')[seeds.index(seed)])
    return np.vstack([y[0],d.reshape(-1,4)])
def clock(key,t,y,bad,ev):
    assert not bad[0] and len(y)==len(bad)==len(t)
    changes=1+np.flatnonzero(bad[1:]!=bad[:-1])
    crosses=changes[bad[changes]]
    for k,i in enumerate(changes):
        ev.append(dict(**key,kind=('reexit' if k else 'first') if bad[i] else 'return',left=t[i-1],right=t[i],before=y[i-1],after=y[i],sign=int(np.sign(y[i] if bad[i] else y[i-1]))))
    ix=np.flatnonzero(t>=key['epoch']);mx=ix[np.argmax(abs(y[ix]))] if len(ix) else None
    return dict(**key,cut=t[-1],first=t[crosses[0]] if len(crosses) else -1,direction=int(np.sign(y[crosses[0]]))if len(crosses) else 0,exits=len(crosses),returns=len(changes)-len(crosses),censored=not len(crosses),peak=abs(y[mx]) if mx is not None else np.nan,peak_at=t[mx] if mx is not None else -1,final=y[-1],peak_history=max(abs(y)),max_jump=max(abs(np.diff(y)),default=0.))
def features(p,bg):
    c=.5*(bg[:,0]+bg[:,1]);u=p-c
    a,k,l,h,s=el(u,mu)
    E=np.arctan2(s,1-np.hypot(u[:,0],u[:,1])/a)
    lam=np.arctan2(l,k)+E-s
    return dict(a=a,ex=k,ey=l,e=np.hypot(k,l),longitude_deg=np.rad2deg(np.angle(np.exp(1j*lam))))
def audit():
    assert len(batches())==36
    so=library();paths={};summary=[];events=[];clocks=[];ed=[];hist=[];control=[]
    # Exact Stage 16 right endpoint at the seam. Later 256-per-segment observations use the same ephemeris.
    bg=background(so,400)
    prefix={seed:prior(so,'Y',seed) for seed in ['C128','N96']}
    cuts={}
    for r in rows:
        key,info,edge,dense=saved(r)
        seed,i,src,n=[key[v]for v in ('seed','epoch','source','n')]
        j=info['stop'];lo=(i-1500)*256;hi=(j-1500)*256
        b1=key['study']=='B1'
        v=np.vstack([edge[0],dense.reshape(-1,4)])
        r0=bg[lo:hi+1];u=v-.5*(r0[:,0]+r0[:,1]);a,ex,ey,h,s=el(u,mu);e=np.hypot(ex,ey)
        ratio=np.linalg.norm(r0[:,1,:2]-r0[:,0,:2],axis=1)/(2*a)
        assert h.min()>0 and a.min()>0 and a.max()<5 and e.max()<=.44 and ratio.max()<=.21
        info.update(a_min=a.min(),a_max=a.max(),e_min=e.min(),e_max=e.max(),ratio_max=ratio.max(),h_min=h.min(),a_end=a[-1],e_end=e[-1],**dict(zip(['x','y','px','py'],v[-1])))
        summary.append(info)
        if not b1:continue
        if (seed,src) not in paths:paths[seed,src]=oldpath(so,seed,src)
        p=paths[seed,src];assert bits(p[lo],v[0])
        y=np.vstack([p[:lo],v]);g=bg[:hi+1]
        obs={};history=prefix[seed]
        for tag,ar in [('canonical',y),('velocity',vstate(so,y,g,'Y'))]:
            raw,a,e,h=angle(ar,g)
            z=unwrap(raw[::256],history[tag][-1]);obs[tag]=np.r_[history[tag][:-1],z]
            resid=[]
            for m in (64,256):
                step=256//m;series=unwrap(raw[::step],z[0]);te=1500+np.arange(len(series))/m
                residue=max(abs(series[::m]-z));resid.append(residue)
                record=clock(dict(**key,clock=tag+'_'+str(m)),te,series,abs(series)>180,events)
                clocks.append(dict(**record,wind=residue,max_e=e[lo::step].max()))
                assert residue<1e-6
            hist.append(dict(**key,obs=tag,seam=z[i-1500],pre_peak=max(abs(obs[tag][:i-1299])),wind=max(resid),old_shared=lo+1))
        can=obs['canonical'];vel=obs['velocity'];trio=np.lib.stride_tricks.sliding_window_view(can,3)
        for label,series,offset in [('canonical',can,0),('velocity',vel,0),('median3',np.median(trio,axis=1),1),('first3',can[:-2],0)]:
            bad=(abs(trio)>180).all(axis=1) if label=='first3' else abs(series)>180
            clocks.append(dict(**clock(dict(**key,clock=label),np.arange(len(series))+1300+offset,series,bad,events),wind=np.nan,max_e=np.nan))
        f=features(v,r0)
        for k,w in enumerate(edge):
            ed.append(dict(**key,t=i+k,canonical=can[i+k-1300],velocity=vel[i+k-1300],**{z:f[z][256*k] for z in f},**dict(zip(['x','y','px','py'],w))))
    a=tab('runs',summary);b=tab('clocks',clocks);tab('edges',ed);tab('history',hist)
    tab('events',events,'id study seed epoch source n clock kind left right before after sign'.split())
    print('Controls, total, completed steps',sum(a.native==1),len(a),int(a.steps.sum()),flush=True)
    print('Timeouts / guards / events',sum(a.timeout),sum(a.guard!=0),len(events),'winding',b.wind.max(),flush=True)
    print('Canonical bounds',a[['stage_peak_e','e_max','a_max','ratio_max']].max().to_dict(),'min a',a.a_min.min(),'min h',a.h_min.min())
if __name__=='__main__':audit()
