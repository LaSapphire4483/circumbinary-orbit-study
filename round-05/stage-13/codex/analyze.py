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
    return dict(T=raw,sign=sign,med=med,pers=pers,returns=len(back),back=' '.join(map(str,back)),crossings=' '.join(map(str,crossings)),outside=bool(outside[-1]),end=d[-1],peak=max(abs(d[1300:]))),d[1300:]
def score(fn,lib):
    with np.load(fn,allow_pickle=False) as z:
        name=str(z['name']);n=int(z['n']);end=int(z['end']);leg=end-1300;s=z['state'];dense=z['dense'];r=z['records']
        assert list(z['back'])==hashes[:len(r)] and leg==len(s)-1==len(dense)
        assert np.array_equal(s[0,:,0],past[1300,3]) and not s[0,:,1].any()
        assert np.isfinite(s).all() and np.isfinite(dense).all() and np.array_equal(dense[:,-1],s[1:])
        assert np.all(r[:leg,0]==n) and not np.any(r[:leg,1])
        if name!='W':assert not s[...,1].any()
        q=np.concatenate((bg[:len(s)],s[:,None,:,0]),axis=1)
        assert np.array_equal(q[0],past[1300])
        phys=np.array([vcorr(lib,p,[float(name!='control' and i>0)]) for i,p in enumerate(q)])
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
def main():
    build('flow');lib=loadlib('flow')
    rows={};paths={};states={}
    for fn in sorted(Path('data').glob('*.npz')):
        key=fn.stem;rows[key],paths[key],states[key]=score(fn,lib)
    assert len(rows)==8
    pd.DataFrame(rows.values()).to_csv('events.csv',index=False)
    pd.concat(paths.values()).to_csv('edges.csv',index=False)
    pairs=[(f'{a}_{n}',f'{b}_{n}')for n in [96000,128000] for a,b in [('P','K'),('K','W'),('P','W'),('P','control'),('K','control'),('W','control')]]
    pairs+=[(s+'_96000',s+'_128000')for s in ['control','P','K','W']]
    pairs=[paired(a,b,rows,paths,states)for a,b in pairs]
    pd.DataFrame([r for r,f in pairs]).to_csv('contrasts.csv',index=False)
    pd.concat([f for r,f in pairs]).to_csv('separation.csv.gz',index=False,compression=dict(method='gzip',mtime=0))
    print('Scored',len(rows),'paths,',len(pairs),'comparisons, all second-observer checks passed.')
if __name__=='__main__':main()
