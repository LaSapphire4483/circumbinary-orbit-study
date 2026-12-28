"""Rescore the complete unwrapped edge history and pair only on common support."""
from analyze import clock,vcorr,bg,past,H,build,loadlib,hashes
from initial_observer import elements,G
from pathlib import Path
import numpy as np
import pandas as pd
import itertools,os,json,hashlib
root=Path(os.environ['SRC12']).resolve()
rows=('CP','CK','NP','NK')
ns=(96000,128000)
origin=np.fromfile('inputs/states.bin',dtype='<f8').reshape(2,4,4)
def key(n,seed,add):
    return f'{seed}_{add}_{n}'
def bits(a,b):
    return a.dtype==b.dtype and a.shape==b.shape and a.tobytes()==b.tobytes()
def alt(q):
    full=np.concatenate([past[:1300],q])
    t=np.arange(len(full))*H
    centre=full[:,:2].mean(axis=1)
    e,p,_=elements(full[:,3]-centre,G); _,_,l=elements(full[:,2]-centre,G*1.03)
    a=np.degrees(np.unwrap(2*(p-l)));a-=np.median(a[(t>=6000)&(t<=12000)])
    return a[1300:],e[1300:]
def list_transitions(d):
    f=np.abs(d)>180
    return (' '.join(str(1301+i) for i in np.flatnonzero((~f[:-1])&f[1:])),
            ' '.join(str(1301+i) for i in np.flatnonzero(f[:-1]&(~f[1:]))))
def first_above(d,threshold):
    indices=np.flatnonzero(abs(d)>threshold)
    return 1301+int(indices[0]) if len(indices) else -1
def gap(a,b,cut):
    a=a if 0<=a<=cut else -1;b=b if 0<=b<=cut else -1
    if a<0 and b<0:return 'both_censored'
    if a<0:return '>'+str(cut-b)
    if b<0:return '<'+str(a-cut)
    return a-b
def within(raw,a,b,cut):
    if raw=='both_censored':return 'both_censored'
    if not isinstance(raw,(int,np.integer)):return 'one_censored'
    if a['sign']!=b['sign']:return 'opposite'
    if raw==0:return 'exact'
    if abs(raw)==1:return 'one_edge'
    return 'larger'
def score_path(n,seed,add,lib):
    ident=key(n,seed,add);f=Path('data')/(ident+'.npz')
    z=np.load(f,allow_pickle=False)
    stop=int(z['stop']);legs=stop-1301
    q=z['state'];s=z['dense'];r=z['records']
    assert (int(z['n']),str(z['seed']),str(z['addition']))==(n,seed,add)
    assert bits(q[0],origin[ns.index(n),rows.index(seed)])
    assert 0<=legs<=199 and q.shape==(legs+1,4) and s.shape==(legs,64,4)
    assert bits(q[1:],s[:,-1]) and np.isfinite(q).all() and np.isfinite(s).all()
    assert len(r) in (legs,legs+1) and (r[:legs,0]==n).all() and not r[:legs,1].any()
    assert len(r)==legs or r[-1,1]>0
    assert list(z['back'])==hashes[1:len(r)+1]
    assert stop==1500 or bool(z['timeout']) or len(r)>legs
    post=np.concatenate([bg[1:2+legs],q[:,None,:]],axis=1)
    hist=np.concatenate((past[1300:1301],post))
    phys=np.array([vcorr(lib,w,[float(i>0)]) for i,w in enumerate(hist)])
    a,d=clock(hist);v,dv=clock(phys)
    other,e=alt(hist);other_v,ev=alt(phys)
    checkerr=max(max(abs(d-other)),max(abs(dv-other_v)))
    assert list_transitions(other)==(a['crossings'],a['back'])
    assert list_transitions(other_v)==(v['crossings'],v['back'])
    assert checkerr<1.e-7
    assert not (abs(d[0])>180) and len(d)==legs+2
    raw=dict(id=ident,n=n,seed=seed,add=add,stop=stop,steps=int(r[:,0].sum()),accepted_legs=legs,guard=int(r[:,1].max()),timeout=bool(z['timeout']),**a,**{'v_'+k:x for k,x in v.items()},
       peak_e_stage=float(np.max(r[:,2])),peak_e_edge=float(max(e)),peak_e_velocity=float(max(ev)),
       max_velocity_shift=float(max(abs(d-dv))),max_alternate_gap=float(checkerr),
       max_edge_increment=float(max(abs(np.diff(d)))),max_edge_increment_v=float(max(abs(np.diff(dv)))))
    for ed in [1301,1302,1303,1422,1423,1424,1425]:
        raw['a'+str(ed)]=d[ed-1300] if ed<=stop else np.nan
    raw['margin1423']=abs(raw['a1423'])-180
    raw['signed_margin_neg1423']=-180-raw['a1423']
    trace=pd.DataFrame(dict(id=ident,edge=np.arange(1301,stop+1),year=np.arange(1301,stop+1)*H,angle=d[1:],physical=dv[1:],e=e[1:],e_velocity=ev[1:],x=q[:,0],y=q[:,1],px=q[:,2],py=q[:,3],peak=np.r_[np.nan,r[:legs,2]]))
    replay=None
    if seed=='C'+add:
        old=np.load(root/'data'/f'{add}_{n}.npz',allow_pickle=False)
        oq=old['state'][1:legs+2,:,0]; od=old['dense'][1:legs+1,:,:,0];ot=old['records'][1:legs+1]
        def mismatch(u,w):
            assert u.shape==w.shape
            ij=np.argwhere(u.view(np.uint64)!=w.view(np.uint64))
            return '' if not len(ij) else str(ij[0].tolist())
        replay=dict(id=ident,stop=stop,edge_count=len(q),dense_count=s.shape[0]*64,edge_bits=bits(q,oq),dense_bits=bits(s,od),telemetry_bits=bits(r[:legs],ot),first_edge_index=mismatch(q,oq),first_dense_index=mismatch(s,od),first_telemetry_index=mismatch(r[:legs],ot),max_edge_abs=np.max(abs(q-oq)),max_dense_abs=np.max(abs(s-od),initial=0.))
    return raw,trace,q,replay
def back_at(s,cut):
    return ' '.join([t for t in s.split() if int(t)<=cut])
def compare(left,right,records,traces,states):
    a,b=records[left],records[right]
    cut=min(a['stop'],b['stop']);m=cut-1300
    x,y=traces[left].iloc[:m],traces[right].iloc[:m]
    d=x.angle.to_numpy()-y.angle.to_numpy();v=x.physical.to_numpy()-y.physical.to_numpy()
    q=states[left][:m]-states[right][:m]
    dr=np.hypot(q[:,0],q[:,1]);dp=np.hypot(q[:,2],q[:,3]);ed=x.edge.to_numpy()
    detail=pd.DataFrame(dict(left=left,right=right,edge=ed,dx=q[:,0],dy=q[:,1],dpx=q[:,2],dpy=q[:,3],dr=dr,dp=dp,da=d,dv=v))
    if a['n']!=b['n']:typ='grids_with_own_seeds'
    elif a['seed']==b['seed']:typ='summation'
    elif a['add']==b['add']:
        if a['seed'][0]==b['seed'][0]:typ='inherited_addition'
        elif a['seed'][1]==b['seed'][1]:typ='inherited_program'
        else:typ='both_seed_factors'
    else:typ='combined'
    dt=gap(a['T'],b['T'],cut)
    r=dict(left=left,right=right,kind=typ,cut=cut,T1=a['T'],T2=b['T'],dir1=a['sign'],dir2=b['sign'],dT=dt,status=within(dt,a,b,cut),
        dmed=gap(a['med'],b['med'],cut-1),dpers=gap(a['pers'],b['pers'],cut-2),dphysical=gap(a['v_T'],b['v_T'],cut),
        returns1=back_at(a['back'],cut),returns2=back_at(b['back'],cut),reexits1=back_at(a['crossings'],cut),reexits2=back_at(b['crossings'],cut),
        over1=first_above(d,1),over10=first_above(d,10),over90=first_above(d,90),peak=float(max(abs(d))),at=int(ed[np.argmax(abs(d))]),last=d[-1],peak_dr=dr.max(),peak_dp=dp.max())
    for e0 in [1301,1302,1303,1422,1423,1424,1425]:
        for k,u in [('dr',dr),('dp',dp),('da',d)]:
            r[k+str(e0)]=u[e0-1301] if e0<=cut else np.nan
    return r,detail
def decomposition(records):
    rows_out=[]
    for n in ns:
        for u,w in [('CP','CK'),('NP','NK'),('CP','NP'),('CK','NK')]:
            data=[records[key(n,i,j)] for i in (u,w) for j in 'PK']
            for var in ['T','a1423']:
                a,b,c,d=[x[var] for x in data]
                ok=all(x['stop']==1500 for x in data) and (var!='T' or min(a,b,c,d)>0 and len(set(x['sign'] for x in data))==1)
                row=dict(n=n,seed0=u,seed1=w,variable=var,uP=a,uK=b,wP=c,wK=d,complete_matching=ok)
                if ok:row.update(update_u=b-a,update_w=d-c,seed_P=c-a,seed_K=d-b,interaction=d-c-b+a,diagonal=d-a)
                rows_out.append(row)
    return rows_out
def main():
    build('flow');lib=loadlib('flow')
    records={};traces={};states={};replays=[]
    for n,seed,add in itertools.product(ns,rows,'PK'):
        rec,path,q,rep=score_path(n,seed,add,lib);i=rec['id']
        records[i]=rec;traces[i]=path;states[i]=q
        if rep:replays.append(rep)
    summary=pd.DataFrame(records.values())
    summary.to_csv('events.csv',index=False)
    pd.DataFrame(replays).to_csv('restarts.csv',index=False)
    edges=pd.concat(traces.values(),ignore_index=True)
    edges.to_csv('edges.csv',index=False)
    edges[edges.edge.isin([1301,1302,1303,1422,1423,1424,1425])].to_csv('selected-edges.csv',index=False)
    pairs=[(x,y) for x,y in itertools.combinations(records,2) if records[x]['n']==records[y]['n'] or x.rsplit('_',1)[0]==y.rsplit('_',1)[0]]
    assert len(pairs)==64
    outcomes=[compare(x,y,records,traces,states) for x,y in pairs]
    pd.DataFrame([v[0] for v in outcomes]).to_csv('pairs.csv',index=False)
    pd.concat([v[1] for v in outcomes],ignore_index=True).to_csv('separation.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    pd.DataFrame(decomposition(records)).to_csv('contrasts.csv',index=False)
    print('paths',len(records),'pairs',len(outcomes),'self restarts',len(replays))
if __name__=='__main__':main()
