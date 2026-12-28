"""Score complete edge histories. Preserve crossing signs, censoring and every return."""
import os,sys
from pathlib import Path
sys.path.insert(0,'src')
from common import *
from initial_observer import observe
P=Path(os.environ.get('EP12','../shared')).resolve()
sys.path.insert(0,str(P))
from expand import anchor
bg=anchor()[::65,:,:,0]
past=archive(9)
hashes=[r[:64] for r in (P/'cells.sha256').read_text().splitlines()]
arms=('full','drop10','drop11','both')
ns=(96000,128000)
masks=dict(zip(arms,[(0,0),(1,0),(0,1),(1,1)]))
def clock(p):
    q=np.concatenate((past[:1300],p))
    raw,d=outer(q)
    t=np.arange(len(d))*H
    outside=(t>6000)&(abs(d)>180)
    median=np.median(np.stack((d[:-2],d[1:-1],d[2:])),axis=0)
    def first(v,off=0):
        a=np.flatnonzero(v)
        return int(a[0]+off) if len(a) else -1
    med=first((abs(median)>180)&(t[1:-1]>6000),1)
    pers=first(outside[:-2]&outside[1:-1]&outside[2:])
    back=np.flatnonzero(outside[:-1]&~outside[1:])+1
    crossings=np.flatnonzero(~outside[:-1]&outside[1:])+1
    assert (raw,pers,med,len(back))==observe(q,H)
    sign=int(np.sign(d[raw])) if raw>=0 else 0
    def post(z):
        b=np.flatnonzero((abs(z)>180)&(t[:len(z)]>6000))
        return ' '.join(map(str,b[np.r_[True,np.diff(b)>1]])) if len(b) else ''
    trace=outside[:-2]&outside[1:-1]&outside[2:]
    centre=np.r_[0.,median]
    stable=np.where(trace,d[:-2],0.)
    def changes(v):
        b=np.flatnonzero((abs(v)>180)&(t[:len(v)]>6000))
        return ' '.join(str(i+1) for i in b if i<len(v)-1 and abs(v[i+1])<=180)
    def value(i):
        return d[i] if i>=0 else np.nan
    return dict(T=raw,sign=sign,med=med,pers=pers,med_sign=int(np.sign(centre[med])) if med>=0 else 0,pers_sign=int(np.sign(d[pers])) if pers>=0 else 0,
           med_cross=post(centre),med_back=changes(centre),pers_cross=post(stable),pers_back=changes(stable),
           prev=value(raw-1),hit=value(raw),returns=len(back),back=' '.join(map(str,back)),crossings=' '.join(map(str,crossings)),outside=bool(outside[-1]),end=d[-1],peak=max(abs(d[1300:]))),d[1300:]
def score(fn,lib):
    with np.load(fn,allow_pickle=False) as z:
        name=str(z['name']);n=int(z['n']);end=int(z['end']);leg=end-1300;s=z['state'];dense=z['dense'];r=z['records']
        assert list(z['back'])==hashes[:len(r)] and leg==len(s)-1==len(dense)
        assert np.array_equal(s[0,:,0],past[1300,3]) and not s[0,:,1].any()
        assert np.isfinite(s).all() and np.isfinite(dense).all() and np.array_equal(dense[:,-1],s[1:])
        assert np.all(r[:leg,0]==n) and not np.any(r[:leg,1])
        assert name in masks and not s[...,1].any() and not dense[...,1].any()
        q=np.concatenate((bg[:len(s)],s[:,None,:,0]),axis=1)
        assert np.array_equal(q[0],past[1300])
        phys=np.array([vcorr(lib,p,masks[name] if i>0 else (0,0)) for i,p in enumerate(q)])
        c,d=clock(q);v,dv=clock(phys)
        full=q.astype(np.longdouble)
        full[:,3]+=s[:,:,1].astype(np.longdouble)
        zc=clock(full)[0]
        row=dict(arm=name,n=n,stop=end,steps=int(r[:,0].sum()),guard=int(r[:,1].max()),timeout=bool(z['timeout']),emax=r[:,2].max(),**c,**{'v_'+k:x for k,x in v.items()},max_dv_angle=float(max(abs(dv-d))),check_T=zc['T'])
        path=pd.DataFrame(dict(arm=name,n=n,edge=np.arange(1300,end+1),year=H*np.arange(1300,end+1),angle=d,physical=dv,
              x=s[:,0,0],y=s[:,1,0],px=s[:,2,0],py=s[:,3,0],epeak=np.r_[np.nan,r[:leg,2]]))
        return row,path,s
def paired(a,b,records,paths,states):
    x=records[a];y=records[b];stop=min(x['stop'],y['stop'])
    xx=paths[a].iloc[:stop-1299];yy=paths[b].iloc[:stop-1299]
    d=xx.angle.to_numpy()-yy.angle.to_numpy()
    q=(states[a][:len(d)]-states[b][:len(d)]).sum(-1)
    f=pd.DataFrame(dict(first=a,second=b,edge=xx.edge,delta_angle=d,delta_physical=xx.physical-yy.physical,delta_r=np.hypot(q[:,0],q[:,1]),delta_p=np.hypot(q[:,2],q[:,3])))
    def over(t):
        ix=np.flatnonzero(abs(d)>t)
        return int(ix[0])+1300 if len(ix) else -1
    def compare(key,tail):
        cut=stop-tail
        u,v=x[key],y[key]
        if u>cut or u<0:u=-1
        if v>cut or v<0:v=-1
        if u==v==-1:return 'both_censored'
        if u==-1:return '>'+str(cut-v)
        if v==-1:return '<'+str(u-cut)
        return str(u-v)
    row=dict(first=a,second=b,stop=stop,dT=compare('T',0),dmed=compare('med',1),dpers=compare('pers',2),dvT=compare('v_T',0),
             delta1301=d[1] if len(d)>1 else np.nan,delta1303=d[3] if len(d)>3 else np.nan,
             over1=over(1),over10=over(10),over90=over(90),peak_abs=max(abs(d)),delta_r1301=f.delta_r[1] if len(d)>1 else np.nan)
    def agreement(key):
        if row[key]=='both_censored':return True
        if row[key].startswith(('<','>')):return False
        return abs(int(row[key]))<=1
    row['complete']=stop==1500
    row['consistent']=bool(row['complete'] and all(agreement(k) for k in ('dT','dmed','dpers','dvT')) and all(x[k]==y[k] for k in ('sign','returns','v_sign','v_returns')))
    return row,f
# Each coefficient vector has zero sum. A censored event occurs strictly after the cutoff, if at all.
weights={'X-F':(-1,1,0,0),'D-Y':(0,0,-1,1),'Y-F':(-1,0,1,0),'D-X':(0,-1,0,1),'I':(1,-1,-1,1)}
clocks={'T':0,'med':1,'pers':2,'v_T':0}
def effect(times,wt,cut):
    censor=[w for t,w in zip(times,wt) if w and (t<0 or t>cut)]
    if min(censor or [0])<0<max(censor or [0]):
        return ('?',np.nan)
    val=sum((t if 0<=t<=cut else cut)*w for w,t in zip(wt,times))
    return ('=' if not censor else '>' if min(censor)>0 else '<'),int(val)
def contrast_table(n,table):
    support=min(r['stop'] for r in table)
    limits={'T':'sign','v_T':'v_sign','med':'med_sign','pers':'pers_sign'}
    rows=[]
    for k,pad in clocks.items():
        for label,w in weights.items():
            cut=support-pad
            t=[r[k] for r in table]
            op,val=effect(t,w,cut)
            lim=sum(abs(a) for a in w)//2
            signs=[str(r[limits[k]]) if 0<=r[k]<=cut else '?' for r,a in zip(table,w) if a]
            resolved=(op=='=' and abs(val)>lim) or (op=='>' and val>=lim) or (op=='<' and val<=-lim)
            rows.append(dict(n=n,clock=k,effect=label,cut=cut,relation=op,segments=val,years=H*val,
                bin_threshold=lim,beyond=bool(resolved),signs=' '.join(signs),same_sign=len(set(signs))==1 and '?' not in signs))
    return rows
def validate(fn,source):
    with np.load(fn,allow_pickle=False) as z:
        n=int(z['n']);a=str(z['name']);end=int(z['end']);l=end-1300
        assert fn.stem==f'{a}_{n}' and n in ns and 0<=l<=200
        assert z['state'].shape==(l+1,4,2) and z['dense'].shape==(l,64,4,2)
        assert z['state'][0,:,0].tobytes()==past[1300,3].tobytes()
        assert z['state'][1:].tobytes()==z['dense'][:,-1].tobytes()
        assert len(z['records']) in (l,l+1)
        if len(z['records'])>l:assert z['records'][-1,1]>0
        assert l==200 or bool(z['timeout']) or z['records'][-1,1]>0
        if a!='drop10':return []
        old=np.load(source/f'data/K_{n}.npz',allow_pickle=False)
        rows=[]
        for field in ('state','dense','records','back'):
            b,c=z[field],old[field]
            equal=b.shape==c.shape and b.tobytes()==c.tobytes()
            g=min(len(b),len(c))
            i=next((j for j in range(g) if b[j].tobytes()!=c[j].tobytes()),g if len(b)!=len(c) else -1)
            rows.append(dict(n=n,name=a,field=field,blocks=len(b),exact=equal,first_different_index=i))
        return rows
def first(x,threshold):
    js=np.flatnonzero(np.abs(x)>threshold)
    return int(1300+js[0]) if len(js) else -1
def process(n,table,traces):
    end=min(r['stop'] for r in table);stop=end-1299
    jump=min([r['T'] for r in table if 0<=r['T']<=end]+[end+1])
    out=dict(n=n,edge=np.arange(1300,end+1),before_first=np.arange(1300,end+1)<jump)
    gaps=[]
    for col,tag in [('angle',''),('physical','v_')]:
        z=np.vstack([q[col].to_numpy()[:stop] for q in traces])
        for a,u in zip(arms,z):out[tag+a]=u
        for key,w in weights.items():
            delta=np.array(w)@z
            out[tag+key]=delta
            gaps.append(dict(n=n,channel=col,effect=key,cut=end,last_pre=jump-1,
                    over1=first(delta,1),over10=first(delta,10),over90=first(delta,90),
                    peak_pre=max(abs(delta[:jump-1300])),at_last_pre=delta[jump-1301],peak=max(abs(delta))))
    return pd.DataFrame(out),gaps
def main():
    build('flow');lib=loadlib('flow')
    source=Path(os.environ.get('SRC12',P.parent/'codex'))
    rows={};paths={};states={};proof=[];contrasts=[];trajectory=[];gaps=[]
    for n in ns:
        keys=[]
        for a in arms:
            key=f'{a}_{n}';keys.append(key);fn=Path('data')/(key+'.npz')
            proof.extend(validate(fn,source))
            rows[key],paths[key],states[key]=score(fn,lib)
            r=rows[key];assert r['check_T']==r['T']
            assert r['stop']==1500 or r['guard'] or r['timeout']
        table=[rows[k] for k in keys]
        contrasts.extend(contrast_table(n,table))
        df,stat=process(n,table,[paths[k] for k in keys])
        trajectory.append(df);gaps.extend(stat)
    assert len(rows)==8 and len(proof)==8
    pd.DataFrame(rows.values()).to_csv('events.csv',index=False)
    pd.concat(paths.values()).to_csv('edges.csv',index=False)
    pd.DataFrame(proof).to_csv('control-check.csv',index=False)
    pd.DataFrame(contrasts).to_csv('effects.csv',index=False)
    pd.concat(trajectory).to_csv('angular.csv',index=False)
    pd.DataFrame(gaps).to_csv('onset.csv',index=False)
    pairs=[(f'{a}_{n}',f'{b}_{n}') for n in ns for a in arms for b in arms if arms.index(a)>arms.index(b)]
    pairs+=[(a+'_128000',a+'_96000')for a in arms]
    pairs=[paired(a,b,rows,paths,states)for a,b in pairs]
    pd.DataFrame([r for r,f in pairs]).to_csv('pairs.csv',index=False)
    pd.concat([f for r,f in pairs]).to_csv('separation.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    print('audited',len(rows),'paths,',sum(r['steps'] for r in rows.values()),'steps,',len(contrasts),'effects')
if __name__=='__main__':main()
