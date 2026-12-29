"""Check the historical observer against all 8 archived edge histories and old native controls."""
from observe import *
from cadence import table as archived
def validate():
    so=library();old_values=archived('B-boundaries.csv')
    rows=[]
    for arm in arms:
        for seed in seeds:
            code=seed[0];n=int(seed[1:])*1000
            z=own(arm,n)['state'] if code=='C' else neon(arm,n)['planet_edges']
            ref=old_values.query('arm==@arm and team==@code and n==@n').sort_values('edge')
            p=prior(so,arm,seed)
            assert np.array_equal(ref.edge,np.arange(1300,1901))
            item=dict(arm=arm,seed=seed)
            for tag,scol,x in [('canonical','can',z),('velocity','vel',vstate(so,z,q[200:],arm))]:
                a=unwrap(angle(x,q[200:])[0],p[tag][-1])
                rows0=np.r_[p[tag][:-1],a];gap=abs(rows0-ref[scol].to_numpy())
                item[tag+'_residual']=gap.max()
                item[tag+'_peak']=abs(rows0[200:]).max()
                assert gap.max()<1e-6
            rows.append(item)
    r=tab('history_check',rows)
    print('historical values checked',len(rows)*2*601,'max residual deg',max(r.canonical_residual.max(),r.velocity_residual.max()))
if __name__=='__main__':validate()
