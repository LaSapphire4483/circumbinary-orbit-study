"""Pointwise contrasts on unwrapped angles. Never subtract unrelated extrema."""
import numpy as np,pandas as pd
from perturb import units
from observe import tab
G=[96000,128000]
def table(name):return pd.read_csv(name+'.csv',float_precision='round_trip')
def key(a,s,n):return f'{a}_{s}_{n}'
def matrix(a):
    for team in 'CN':
        for g in (96,128):
            s=team+str(g)
            yield 'grid',key(a,s,G[0]),key(a,s,G[1])
        for n in G:yield 'start',key(a,team+'96',n),key(a,team+'128',n)
        yield 'diagonal',key(a,team+'96',G[0]),key(a,team+'128',G[1])
        yield 'opposite',key(a,team+'96',G[1]),key(a,team+'128',G[0])
    for g in (96,128):
        for n in G:yield 'producer',key(a,'C'+str(g),n),key(a,'N'+str(g),n)
def aggregate(v,t):
    return dict(start=v[0],end=v[-1],rms=np.sqrt(np.mean(v**2)),peak=abs(v).max(),
                peak_at=t[abs(v).argmax()],signed_peak=v[abs(v).argmax()])
def compare():
    paths={key(a,s,n):g.drop(columns=['arm','seed','n']).set_index('t') for (a,s,n),g in table('edges').groupby(['arm','seed','n'])}
    assert len(paths)==16
    for df in paths.values():
        assert np.array_equal(df.index,np.arange(1500,1500+len(df)))
    rows=[];series=[];detail=[];effects=[];audit=[]
    for arm in 'YD':
        for what,left,right in matrix(arm):
            a,b=paths[left],paths[right];l=min(len(a),len(b))
            t=a.index.to_numpy()[:l];d=b.to_numpy()[:l]-a.to_numpy()[:l]
            states=(b[['x','y','px','py']].to_numpy()[:l]-a[['x','y','px','py']].to_numpy()[:l])/units
            dst=np.linalg.norm(states,axis=1)
            if what=='grid':assert dst[0]==0
            for ch in ('canonical','velocity'):
                v=b[ch].to_numpy()[:l]-a[ch].to_numpy()[:l]
                item=dict(arm=arm,contrast=what,left=left,right=right,obs=ch)
                for first,last in [(1500,1900)]+[(i,i+100)for i in range(1500,1900,100)]:
                    keep=(t>=first)&(t<=last)
                    if not np.any(keep):continue
                    z=v[keep];u=t[keep];s=dst[keep]
                    kw=dict(**item,window=f'{first}-{last}',cut=u[-1],**aggregate(z,u),state_start=s[0],
                        state_end=s[-1],state_peak=s.max(),state_peak_at=u[s.argmax()])
                    for h in (1,5,10,30,90):
                        hit=u[abs(z)>h];kw['gt'+str(h)]=hit[0] if len(hit)else -1
                    rows.append(kw)
                if ch=='canonical':
                    series.extend([dict(**item,t=i,gap=g,distance=m,dr=dr,dp=dp) for i,g,m,dr,dp in
                        zip(t,v,dst,np.linalg.norm(states[:,:2],axis=1),np.linalg.norm(states[:,2:],axis=1))])
        for side in 'CN':
            names=[key(arm,side+str(g),n)for g in [96,128]for n in G]
            sets=[paths[i]for i in names];l=min(map(len,sets));t=sets[0].index.to_numpy()[:l]
            for ch in ('canonical','velocity'):
                a,b,c,d=[x[ch].to_numpy()[:l] for x in sets]
                e1=b-a;e2=d-c;s1=c-a;s2=d-b;inter=e2-e1;diag=d-a
                assert max(abs(inter-(s2-s1)))<1e-11
                assert max(abs(e1+s2-diag))<1e-11 and max(abs(s1+e2-diag))<1e-11
                item=dict(arm=arm,producer=side,obs=ch)
                def cancel(x,y):
                    total=abs(x)+abs(y)
                    return np.divide(total-abs(diag),total,out=np.zeros_like(total),where=total>0)
                ci=cancel(e1,s2);cj=cancel(s1,e2)
                for j in range(l):
                    detail.append(dict(**item,t=t[j],a=a[j],b=b[j],c=c[j],d=d[j],grid96=e1[j],
                        grid128=e2[j],seed96=s1[j],seed128=s2[j],diagonal=diag[j],interaction=inter[j],
                        cancel_grid_first=ci[j],cancel_seed_first=cj[j]))
                for name,z in [('diagonal',diag),('grid96',e1),('grid128',e2),('seed96',s1),('seed128',s2),('I',inter)]:
                    effects.append(dict(**item,term=name,cut=t[-1],**aggregate(z,t)))
                for label,z,w,frac in [('grid_first',e1,s2,ci),('seed_first',s1,e2,cj)]:
                    den=abs(z)+abs(w)
                    for title,i in [('largest_path',den.argmax()),('peak_diagonal',abs(diag).argmax()),('peak_I',abs(inter).argmax())]:
                        audit.append(dict(**item,path=label,criterion=title,t=t[i],first=z[i],second=w[i],diagonal=diag[i],
                                          cancel=frac[i],cancel_integrated=1-abs(diag).sum()/den.sum() if den.sum()>0 else 0))
    f=tab('gaps',rows);tab('state_gaps',series);tab('factorial',detail);tab('terms',effects);tab('cancellation',audit)
    print('pair windows',len(f),'pointwise interaction checks',len(detail))
    r=table('runs');clocks=table('clocks');dense=table('samples')
    ok=r.loc[r.native,['edge_bits','dense_bits','stats_bits']].eq(1).all().all() and r[r.native]['last'].eq(1900).all()
    assert r.native.sum()==4 and len(r)==16 and len(clocks)==len(dense)==64
    print('all native controls exact',ok)
    w=f.query('window=="1500-1900" and obs=="canonical"')
    decisions=[]
    def record(label,condition,passed,fail=False):
        decisions.append(dict(prediction=label,condition=condition,status='fail' if fail else 'pass' if passed else 'open',
                              native_replay=ok))
    record('P1','16 paths, 4 clocks',(r['last']==1900).all() and (clocks['T']==-1).all(),(clocks['T']>0).any())
    for row in w.query('arm=="D" and contrast in ("start","grid")').itertuples():
        expect_large=row.contrast=='start' and row.left[2]=='C'
        good=row.peak>10 if expect_large else row.peak<10
        record('P2' if row.contrast=='start' else 'P3',row.left+' vs '+row.right,good and (expect_large or row.cut==1900),
               not good and (not expect_large or row.cut==1900))
    early=[];unknown=0
    for s in ('C96','C128','N96','N128'):
        y,d=[w[w.left.eq(key(a,s,96000))&w.contrast.eq('grid')].iloc[0] for a in 'YD']
        last=min(y.cut,d.cut);a,b=y.gt10,d.gt10
        clear=0<a<=last and (b<0 or b>a)
        open_case=last<1900 and not(0<a<=last or 0<b<=last)
        if open_case:unknown+=1
        early.append(dict(seed=s,Y=a,D=b,cut=last,earlier=clear,unresolved=open_case))
    tab('onsets',early);count=sum(int(x['earlier'])for x in early)
    record('P4',f'{count} earlier, {unknown} unresolved',count>=3,count+unknown<3)
    tab('verdict',decisions)
if __name__=='__main__':compare()
