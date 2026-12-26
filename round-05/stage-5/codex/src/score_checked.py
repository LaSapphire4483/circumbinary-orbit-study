"""Reevaluate the historical thresholds and score the revised protocol."""
import os,sys
from orbit import *
from run5 import forcecheck
s4=Path(os.environ['S4'])
forcecheck()
def rel(x):return float(np.ptp(x)/abs(np.mean(x)))
def check(z):
    assert str(z['status'])=='finished'
    logs=z['logs'];n=len(z['lag'])
    k=np.arange(1,1501)
    assert np.array_equal(np.isfinite(logs),(k[:,None]%z['lag']==0)|(k[:,None]==1500))
    assert np.isfinite(z['states']).all()
    return np.nansum(logs,axis=0)/T
def stable_rate(z,idx,i,j):
    # two specified edges always fall on the one-segment reset grid
    return z['logs'][i:j,idx].sum()/((j-i)*H)
def rate_row(name,z):
    rates=check(z)
    return dict(case=name,precursor=stable_rate(z,0,780,1224),late=stable_rate(z,0,1230,1500),full=rates[0],full32=rates[1],cadence_abs=abs(rates[0]-rates[1]))
cases=['kepler','static','coarse','fine']
ks=np.load(r/'kepler.npz'); t=ks['t'];x=ks['states'][0,3]
w=kepler(x+np.array([1j*1e-20*A,0,0,0]),t)
exact=np.log(norm(w.imag/1e-20/[A,A,V,V]))
print('analytic Kepler',exact[-1]/T,'max position error',max(norm(w.real[:,:2]-ks['states'][:,3,:2])))
print('Kepler max absolute log diff',max(abs(exact-np.r_[0,ks['logs'][:,0].cumsum()])))
rates=[];a2=[];offsets=[];p4=[]
for name in cases:
    z=np.load(r/f'{name}.npz');v=check(z)
    ref=np.load(s4/f'codex/results/{name}.npz')['states'][:,:6]
    print(name,'max abs stage 4 state difference',abs(z['states']-ref).max())
    rates.append(rate_row(name,z))
    for ix,method in [(2,'offset'),(10,'ordinary')]:
        block=v[ix:ix+4].reshape(2,2)
        scale=rel(np.median(block,axis=0));period=rel(np.median(block,axis=1))
        a2.append(dict(case=name,method=method,scale=scale,period=period,passes=max(scale,period)<.25))
    for j in range(2,10):
        value=exact[-1]/T if name=='kepler' else v[0]
        a=dict(case=name,lag=z['lag'][j],amplitude=z['eps'][j],offset=v[j],tangent=v[0],offset_abs_error=abs(v[j]-value),offset_rel_error=abs(v[j]/value-1),peak_at_boundary=z['norms_before'][:,j].max())
        if j<6:
            a.update(ordinary=v[j+8],ordinary_abs_error=abs(v[j+8]-value),tenfold=abs(v[j]-value)<.1*abs(v[j+8]-value))
        offsets.append(a)
    for lo,hi in [(12000,19000),(19000,T)]:
        q=[];base=[]
        for j in range(6,10):
            k=np.arange(1,1501);lag=z['lag'][j]
            mask=(k%lag==0)&((k-lag)*H>=lo-1e-6)&(k*H<=hi+1e-6)
            q.append(z['logs'][mask,j].sum()/(mask.sum()*H*lag))
            base.append(ks['logs'][mask,j].sum()/(mask.sum()*H*lag))
        gap=np.min(np.subtract(q,base));spread=np.ptp(q)/abs(np.median(q))
        p4.append(dict(case=name,start=lo,r1a=q[0],r1b=q[1],r4a=q[2],r4b=q[3],gap=gap,spread=spread,passes=gap>=.001 and spread<=.5))
R,F,B,P=map(pd.DataFrame,[rates,offsets,a2,p4])
print('offsets',F.query('case=="kepler" or case=="fine"').to_string(index=False,float_format=lambda v:f'{v:.6g}'))
print(B.to_string(index=False)); print(P.to_string(index=False));print(R.to_string(index=False))
for nm,df in [('rates',R),('offsets',F),('a2',B),('p4',P)]:df.to_csv(r/f'{nm}.csv',index=False)
prior=pd.read_csv(s4/'cross-review/matched_growth.csv').pivot(index='case',columns='window',values='rate')
pri=prior.loc[['ias15','ias15_eps1e11','whfast_dt','whfast_dt2'],['precursor','late','full']]
joined=pd.concat([pri,R.set_index('case')[['precursor','late','full']].loc[['coarse','fine']]])
joined.to_csv(r/'joined.csv')
lim=(5*R.set_index('case').loc[['kepler','static'],['precursor','late']].max()).clip(lower=.0001)
q1=abs(R.full.iloc[0]-exact[-1]/T)<1e-7 and R.cadence_abs.max()<1e-6
pairs=F.query('case=="kepler" and lag in [6,32]')
count=sum(int(x) for x in pairs.tenfold)
assert len(pairs)==4 and count==int(np.count_nonzero(pairs.offset_abs_error.values<0.1*pairs.ordinary_abs_error.values))
q2=count>=3
print('Q2 validated count',count)
q4=(joined[['precursor','late']]>lim).all().all() and (joined.late>joined.precursor).all()
p4new=P[P['case'].isin(['fine','coarse'])].groupby('start').passes.all().any()
decision=dict(Q1=bool(q1),Q2=bool(q2),Q3_p4_retest=bool(p4new),Q4=bool(q4),advance=bool(q1 and q4),thresholds=lim.to_dict(),relative_full_spread=rel(joined.full.to_numpy()))
print(decision)
(r/'decision.json').write_text(json.dumps(decision,indent=2))
