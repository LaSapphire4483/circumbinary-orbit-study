"""Reconstruct every angle from planet and primary coordinates using the older common observer."""
from common import *
from functools import lru_cache
@lru_cache(None)
def initial(seed,arm='Y'):
    h=seed[0];k=int(seed[1:])*1000
    u=get(arm,h,k,True)[0]
    assert equal(u[0],history[-1,3]) and equal(u[-1],old16('C',arm,seed,128000)[0][0])
    early={}
    for tag,x in [('can',u),('vel',physical(u,q[:201],arm,np.arange(1300,1501)))]:
        f=obs(x,q[:201])[0];z=unwrap(f,prev[-1]);assert max(abs(z))<180
        early[tag]=z
    return early
def first(t,x):
    ix=np.flatnonzero(x);return t[ix[0]] if len(ix)else -1
def info(key,lab,t,y,bad):
    assert not bad[0];i=key['epoch'];v=t>=i
    cross=np.flatnonzero(np.diff(bad.astype(int)))+1;ex=cross[bad[cross]]
    for j in cross:
        events.append(dict(**key,clock=lab,t=t[j],sign=np.sign(y[j] if bad[j] else y[j-1]),kind=('return' if not bad[j]else ('first' if j==ex[0]else 'reexit'))))
    return dict(**key,clock=lab,cut=t[-1],first=first(t,bad),censored=not len(ex),direction=int(np.sign(y[ex[0]])) if len(ex)else 0,returns=len(cross)-len(ex),reexits=max(0,len(ex)-1),peak=max(abs(y[v])),at=t[v][np.argmax(abs(y[v]))],end=y[-1],peak_including_prior=max(abs(y)),max_step=max(abs(np.diff(y))))
def elements(p,b):
    e,w,m,a,h=el(p-b[:,:2].mean(axis=1),mu)
    return dict(a=a,e=e,ex=e*np.cos(w),ey=e*np.sin(w),ml=np.rad2deg(np.angle(np.exp(1j*(w+m)))))
def audit():
    bg=background(1500,400,256)
    logs=[];clocks=[];dense=[];edges=[];obscheck=[]
    cod=read(C17/'edges.csv').set_index(['id','t'])
    neo=read(N17/'data/b1_edge_trajectories.csv').set_index(['seed','start_seg','source','steps_per_seg','edge'])
    for team in 'CN':
        for r in plan:
            seed,src,i,n,end=r['seed'],r['source'],int(r['start']),int(r['steps_per_segment']),int(r['stop'])
            x,sub=raw(team,r);y=np.vstack([x[0],sub.reshape(-1,4)])
            offset=(i-1500)*256;b=bg[offset:(end-1500)*256+1]
            e,w,m,a,h=el(y-b[:,:2].mean(axis=1),mu)
            ratio=norm(b[:,0,:2]-b[:,1,:2])/(2*a)
            safe=(h>0)&(a>0)&(a<5)&(e<=.44)&(ratio<=.21)
            key=dict(team=team,id=r['id'],seed=seed,epoch=i,source=src,n=n)
            logs.append(dict(**key,group=r['study'],count=len(y),violations=(~safe).sum(),e_peak=max(e),a_min=min(a),a_max=max(a),min_h=h.min(),max_ratio=ratio.max()))
            assert safe.all()
            if r['study']!='B1':continue
            old,osub=old16(src,'Y',seed,128000)
            assert equal(old[i-1500],x[0])
            p0=np.vstack([old[0],osub[:i-1500].reshape(-1,4),y[1:]])
            assert equal(p0[offset:],y)
            ti=1500+np.arange(len(bg))/256
            u0=initial(seed)
            dv={};all_t={};wind=[]
            for tag,state in [('can',p0),('vel',physical(p0,bg,'Y',ti))]:
                r0,ee,aa,_=obs(state,bg)
                bs=unwrap(r0[::256],u0[tag][-1])
                w0=np.r_[u0[tag][:-1],bs]
                all_t[tag]=w0
                for k in (64,256):
                    step=256//k;rr=unwrap(r0[::step],bs[0]);tt=ti[::step]
                    wind0=max(abs(rr[::k]-bs));wind.append(wind0);assert wind0<1.e-6
                    row=info(key,tag+str(k),tt,rr,abs(rr)>180)
                    dense.append(dict(**row,wind=wind0,e_peak=max(ee[offset::step]),a_min=min(aa[offset::step]),a_max=max(aa[offset::step])))
                    if k==256:dv[tag]=rr[offset:]
            w=all_t['can'];h=all_t['vel'];box=np.lib.stride_tricks.sliding_window_view(w,3)
            for lab,v,off in [('raw',w,0),('phys_raw',h,0),('med3',np.median(box,axis=1),1),('persist3',w[:-2],0)]:
                bad=(abs(box)>180).all(axis=1)if lab=='persist3'else abs(v)>180
                clocks.append(info(key,lab,np.arange(len(v))+1300+off,v,bad))
            np.savez(L/(team+r['id']+'.npz'),p=y,can=dv['can'],vel=dv['vel'])
            elem=elements(x,b[::256]);z=w[i-1300:];v=h[i-1300:]
            if team=='C':
                ref=cod.loc[r['id']];cc,vv,ap,ep=(ref[f].values for f in ['canonical','velocity','a','e'])
            else:
                ref=neo.loc[(seed,i,src,n),:];cc,vv,ap,ep=(ref[f].values for f in ['theta_can_deg','theta_phys_deg','a_p','e_p'])
            obscheck.append(dict(**key,can=max(abs(z-cc)),vel=max(abs(v-vv)),a=max(abs(elem['a']-ap)),e=max(abs(elem['e']-ep)),wind=max(wind)))
            for j,t0 in enumerate(range(i,end+1)):
                edges.append(dict(**key,t=t0,can=z[j],vel=v[j],**{a0:w1[j]for a0,w1 in elem.items()}))
    v=write('raw_checks',logs);u=write('edge_residuals',obscheck)
    print(v.groupby('team')[['count','violations']].sum(),flush=True)
    print('max residuals',u[['can','vel','a','e','wind']].max().to_dict(),flush=True)
    e=write('edges',edges);f=write('clocks',clocks);k=write('dense',dense)
    pd.DataFrame(events,columns=['team','id','seed','epoch','source','n','clock','t','sign','kind']).to_csv('events.csv',index=False)
    print('events',len(events),len(f),len(k),len(e),flush=True)
    print(pd.concat([f,k]).groupby(['team','clock']).agg({'peak':'max','cut':'min'}).to_string())
events=[]
if __name__=='__main__':audit()
