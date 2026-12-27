"""Post hoc direct comparison of two registered smooth protocols, distinct from the registered path."""
from timing import *
df=pd.read_csv('part2/events.csv')
sw=pd.read_csv('part2/switch.csv')
rows=[]
for n in (32000,64000):
    x=df[df.n==n].set_index('arm')
    s=sw[sw.n==n].set_index('arm')
    a,b='quarter','ramp50'
    r=x.loc[[a,b]]
    assert (r.stop==1500).all() and (r.raw>=0).all() and (r.returns==0).all()
    assert (s.loc[[a,b],'velocity_jump']==0).all() and (s.loc[[a,b],'m']==.5).all()
    for name in [a,b]:
        z=np.load(path(1300,n,name))
        first=z['fine']
        idx=int(3200*s.at[name,'onset'])
        assert np.array_equal(first[:idx+1],np.load(path(1300,n,'base'))['fine'][:idx+1])
        assert abs(np.trapezoid([removed(j/3200,name) for j in range(3201)],dx=1/3200)-.5)<1e-14
    delta=s.loc[b]-s.loc[a]
    for c in ['raw','persist','med','velocity']:
        gap=r.at[b,c]-r.at[a,c]
        rows.append(dict(n=n,clock=c,quarter=r.at[a,c],half=r.at[b,c],delta=gap,years=gap*H,
            da1301=delta.a1301,de1301=delta.e1301,douter1301=delta.outer1301,dpsi10=delta.psi10_end,dpsi11=delta.psi11_end))
y=pd.DataFrame(rows)
y.to_csv('part2/smooth_pair.csv',index=False)
print(y.to_string(index=False))
