"""Independent consistency and endpoint reconstruction from sealed-input coordinates."""
import pandas as pd, numpy as np, math, csv, os, itertools
from pathlib import Path
from hashlib import sha256
from math import hypot,sqrt,fsum
def read(f):return pd.read_csv(f+'.csv',float_precision='round_trip')
def save(name,seq):pd.DataFrame(seq).to_csv(name+'.csv',index=False)
def norm(x):return hypot(*x)
def verdict():
    runs,clocks,cts,pairs,mats,gains,edges,difs,effects=[read(k) for k in ('runs','clocks','contrasts','endpoint','matrices','gains','edges','differences','effects')]
    assert set(runs.id)==set(read('inputs/plan').id) and len(runs)==144 and runs.id.is_unique
    assert len(clocks)==128 and (clocks.groupby('id').size()==8).all()
    assert (runs.query('native==1').shape[0]==4 and sum(runs.native==0)==0)
    assert len(list(Path('data').glob('*.npz')))==144
    assert (runs.query('study=="B1"').steps.sum()==250880000 and runs.query('study=="B2"').steps.sum()==286720000)
    for c in clocks.itertuples():
        offset={'median3':1,'first3':2}.get(c.clock,0)
        assert c.cut==1900-offset and c.censored==(c.exits==0)
    assert len(read('events'))==clocks.exits.sum()+clocks.returns.sum()
    assert abs(effects.total-effects.grid_first-effects.src_second).max()<1e-10
    assert abs(effects.total-effects.src_first-effects.grid_second).max()<1e-10
    assert len(effects)==564 and len(difs)==6*564
    assert len(cts)==72
    e=read('edges');v=e.query('source=="C" and n==128000')
    prior=pd.read_csv(Path(os.environ['T'])/'codex/edges.csv',float_precision='round_trip').query('arm=="Y" and n==128000')
    m=v.merge(prior,on=['seed','t'],suffixes=('_v','_old'))
    assert len(m)==len(v)==564 and (m.canonical_v-m.canonical_old).abs().max()<1.e-8
    assert (m.velocity_v-m.velocity_old).abs().max()<1.e-8
    print('Native records and clocks checked',len(m),'boundaries')
    rows=[]
    def test(name,condition,passed=None,qualified=None):
        a=np.atleast_1d(np.array(condition,dtype=bool));good=np.ones(len(a),dtype=bool) if passed is None else np.atleast_1d(np.array(passed,dtype=bool))
        count=good.sum();assert a.shape==good.shape
        state='refuted' if np.any(good & ~a) else ('supported' if good.all() else 'unresolved')
        rows.append(dict(test=name,registered=name.startswith('P'),status=state,eligible=count,total=len(a),agree=(a & good).sum(),fail=(~a & good).sum(),unresolved=(~good).sum()))
    test('P1',clocks.exits==0)
    sel=cts[(cts.epoch==1720)&(cts.contrast.isin(['source96','source128']))]
    peaks=sel[sel.window=='full'];early=sel[sel.window=='early'].pivot(index='contrast',columns='seed',values='d_gain')
    assert len(peaks)==4 and len(early)==2
    test('P2',np.where(peaks.seed=='C128',peaks.can_peak>10,peaks.can_peak<1))
    test('P3',early.C128/early.N96>2)
    p=pairs[pairs.model=='Y'];g=gains[(gains.model=='Y')&(gains.t==1740)]
    assert len(p)==8 and len(g)==16
    test('P4',p.S_ratio>2,p.both_resolved)
    test('P5',g.rel_res<=.20,g.resolved)
    test('direction',p.S_ratio.between(.8,1.25)&(p.A_ratio>2),p.both_closure)
    save('verdict',rows)
    print(pd.DataFrame(rows).to_string(index=False))
    # Recreate all 16 primary response matrices with a scalar route and solve for the
    # response to the source direction by summing column products coordinate by coordinate.
    scales=[.3,.3,2*math.pi/math.sqrt(.3),2*math.pi/math.sqrt(.3)]
    def delta(x,y):return [(float(q)-float(r))/s for q,r,s in zip(x,y,scales)]
    def endpoints(name):
        with np.load('data/'+name+'.npz',allow_pickle=False) as f:
            u=f['state']
            assert len(u)>=21
            return u[0],u[20]
    tests=[];gains_end=mats[(mats.model=='Y')&(mats.t==1740)]
    for seed,prod,n,eps in itertools.product(['C128','N96'],'CN',[96000,128000],[1e-8,1e-7]):
        name=seed+'_1720_'+prod+'_'
        f0,f1=endpoints(seed+'_1720_C_base_'+str(n))
        h0,h1=endpoints(seed+'_1720_N_base_'+str(n))
        u=delta(f0,h0);w=delta(f1,h1);cent=f1 if prod=='C' else h1
        cols=[];mid=[]
        for k,coord in enumerate(['x','y','px','py']):
            neg,b=endpoints(name+coord+'_'+str(eps)+'_m_'+str(n))
            pos,a=endpoints(name+coord+'_'+str(eps)+'_p_'+str(n))
            step=delta(pos,neg)[k];diff=delta(a,b)
            assert step>0
            cols.append([q/step for q in diff])
            mid.append(norm([x+y for x,y in zip(delta(a,cent),delta(b,cent))])/norm(diff))
        S=norm([x for col in cols for x in col])/2
        pred=[fsum(x*y for x,y in zip(row,u))for row in zip(*cols)]
        G=norm(pred)/norm(u);rel=norm([x-y for x,y in zip(w,pred)])/norm(w)
        def pick(df):return df[(df.seed==seed)&(df.source==prod)&(df.n==n)&(df.eps==eps)].iloc[0]
        orig=pick(g);before=pick(gains_end)
        dM=max(abs(before['M'+str(j)+str(i)]-cols[i][j])for i in range(4) for j in range(4))
        err=max(abs(S/orig.S-1),abs(G/orig.G-1),abs(rel-orig.rel_res),abs(max(mid)-orig.mid))
        assert dM<1.e-8 and err<1.e-8,(err,dM)
        tests.append(dict(seed=seed,source=prod,n=n,eps=eps,S=S,G=G,A=G/S,residual=rel,middle=max(mid),max_error=err,matrix_error=dM))
    save('scalar_check',tests)
    print('Scalar checks',len(tests),max(t['max_error'] for t in tests))
    d=pd.read_csv('dense_gains.csv.gz',float_precision='round_trip')
    assert len(d)==81936
    both=d[d.t%1==0].merge(gains.query('model=="Y"'),on=['seed','source','n','eps','t'],suffixes=('_d','_e'),validate='one_to_one')
    assert len(both)==16*21
    for col in ('S','G','A','sigma','mid','rel_res'):assert np.allclose(both[col+'_d'],both[col+'_e'],rtol=1e-12)
    print('All dense records checked against edges')
if __name__=='__main__':verdict()
