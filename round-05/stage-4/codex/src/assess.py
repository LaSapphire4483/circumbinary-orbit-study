from pathlib import Path
import numpy as np,pandas as pd,json
r=Path('results')
T=json.loads(Path('inputs/v1_calibration.json').read_text())['t_end']
H=T/1500
names=['coarse','fine','kepler','static']
def event(x,limit):
    m=x>limit
    inds=np.flatnonzero(m[:-2]&m[1:-1]&m[2:])
    return int(inds[0]) if len(inds) else None
out=[]; groups=[]; logs={}
for name in names:
    u=np.load(r/(name+'.npz'))
    assert str(u['status'])=='finished' and np.isfinite(u['states']).all()
    logs[name]=u['loggrowth']
    df=pd.read_csv(r/(name+'.csv'))
    for (n,w,s),a in df.groupby(['n','window','sign']):
        assert np.array_equal(a.segment.values,np.arange(1500))
        b=a.groupby(a.segment//5).median(numeric_only=True).drop(columns='segment')
        b['case']=name;b['n']=n;b['window']=w;b['sign']=s
        groups.append(b)
        d=event(b.D.values,.1); g=event(b.G.values,.01)
        val=lambda i,col:np.nan if i is None else b[col].iat[i]
        yd=val(d,'year');yg=val(g,'year');gd=val(d,'G')
        out.append(dict(case=name,n=n,window=w,sign=s,D_year=yd,G_year=yg,G_at_D=gd,angle_at_D=val(d,'delta_lambda_rad'),
            max_G=b.G.max(),max_D=b.D.max(),max_vec=b.delta_vector.max(),max_rg=b.delta_rg.max(),
            max_fit=max(b.fit_rms_ref.max(),b.fit_rms_shadow.max()),P1=gd<.01 and yg-yd>=500,P2=yg>19000,P3=g is None and b.G.max()<.001))
pd.concat(groups).to_csv(r/'grouped.csv',index_label='group')
e=pd.DataFrame(out);e.to_csv(r/'events.csv',index=False)
print(e[['case','n','window','sign','D_year','G_year','G_at_D','angle_at_D','max_G','max_D','max_vec','max_rg','max_fit']].to_string(index=False,float_format=lambda v:f'{v:.5g}'))
wh=[]
for lag in [1,4]:
    v=np.load(r/f'wh64000_{lag}.npz')
    assert str(v['status'])=='finished' and np.isfinite(v['states']).all()
    wh.append(v['loggrowth'][:,0:2] if lag==1 else v['loggrowth'][:,2:])
logs['whfast']=np.column_stack(wh)
res=[]
for lo,hi in [(0,12000),(12000,19000),(19000,T)]:
    for name in ['kepler','coarse','fine','static','whfast']:
        rates=[];counts=[]
        for j,lag in enumerate([1,1,4,4]):
            idx=np.arange(1,1501); col=logs[name][:,j]
            expected=(idx%lag==0)
            assert np.array_equal(np.isfinite(col),expected)
            mask=expected&((idx-lag)*H>=lo-1e-6)&(idx*H<=hi+1e-6)
            rates.append(col[mask].sum()/(mask.sum()*lag*H))
            counts.append(mask.sum())
        a=np.array(rates)
        if name=='kepler': base=a
        gap=(a-base).min(); rel=np.ptp(a)/abs(np.median(a))
        res.append(dict(case=name,start=lo,end=hi,N1=counts[0],N4=counts[2],r1a=a[0],r1b=a[1],r4a=a[2],r4b=a[3],min_gap=gap,spread=rel,passes=gap>=.001 and rel<=.5))
g=pd.DataFrame(res);g.to_csv(r/'growth.csv',index=False)
print(g.to_string(index=False,float_format=lambda v:f'{v:.6g}'))
