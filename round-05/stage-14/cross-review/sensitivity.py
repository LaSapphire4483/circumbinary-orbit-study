"""Post-seal checks based on the archived samples. No new trajectories."""
from compare import *
def main():
    reported={'full':[0.,0.],'drop10':[3.643,3.671],'drop11':[1.199,1.199],'both':[2.863,2.862]}
    tp=read(A/'sampling.csv')
    results=[];checks=[];xgrid=[];audit=[]
    for team,n,arm in itertools.product('CN',ns,arms):
        z=load(N/f'data/b_states/b14_{arm}_rk8_kahan_{n}.npz' if team=='N' else C/f'data/{arm}_{n}.npz')
        x,y=unpack(z,team,200,n)
        a=offset(x,bd);V=vel(x,bd,arm)
        w=x.copy()
        for i in range(1,len(x)):
            w[i,2:]=rhs(ne,'N',x[i],bd[i],arms.index(arm),1.)[:2]
        p=offset(w,bd);pv=offset(V,bd)
        checks.append(dict(team=team,n=n,arm=arm,max_velocity_diff=max(abs(w[:,2:]-V[:,2:]).ravel()),
            max_angle_diff=max(abs(p-pv))))
        assert max(abs(p-pv))<1e-6
        if team=='N':
            peak=max(abs(p-a))
            row=read(N/'data/b_events.csv').set_index(['n_steps_seg','arm']).loc[(n,arm)]
            assert abs(peak-row.max_abs_phys_minus_can_deg)<1e-6
            audit.append(dict(n=n,arm=arm,report=reported[arm][ns.index(n)],csv=row.max_abs_phys_minus_can_deg,
                from_raw=peak,edge=int(np.argmax(abs(p-a))+1300)))
        x64=np.vstack((start,y.reshape(-1,4)))
        b64=np.ascontiguousarray(np.vstack((bd[:1],inner.reshape(-1,3,4))))
        # Subsample only the saved canonical offsets. Odd and even phases have the same cadence.
        d=offset(x64,b64)
        for step in [2,1]:
            for phase in range(1,step+1):
                i=np.arange(phase,len(d),step)
                cutoff=(len(d)-2)//2*2+1 if step==2 else len(d)-1
                # Compare both 32/H subgrids only up to their common last time.
                i=i[i<=cutoff]
                hit=np.r_[False,abs(d[i])>180]
                up=np.flatnonzero(hit[1:]&~hit[:-1]);down=np.flatnonzero(~hit[1:]&hit[:-1])
                first=1300+i[up[0]]/64 if len(up) else -1
                results.append(dict(team=team,n=n,arm=arm,rate=64//step,phase=phase%step,
                    last_observation=1300+i[-1]/64,first=first,returns=len(down),reexits=max(0,len(up)-1),
                    last_exit=1300+i[up[-1]]/64 if len(up) else -1))
    df=table(results,'cadence-offset.csv')
    print(df.groupby(['arm','rate','phase'])[['first','returns','last_exit']].agg(['min','max']).to_string())
    print(table(audit,'report-check.csv').round(6).to_string(index=False))
    print(table(checks,'observers.csv').iloc[:,3:].max())
    ang=read(A/'angles.csv')
    for s,g in ang.groupby('edge'):
        r=dict(edge=s)
        for key in ('F','X','Y','D','I','X_F','D_Y','Y_F','D_X'):
            r[key+'_min']=g[key].min();r[key+'_max']=g[key].max();r[key+'_span']=np.ptp(g[key])
        xgrid.append(r)
    t=table(xgrid,'joint-angles.csv')
    print('max spread through 1383',t[t.edge<=1383].I_span.max())
    for a in [1302,1305,1320,1321,1340,1361,1375,1383]:
        r=t.loc[t.edge==a].iloc[0];print(a,r.I_min,r.I_max)
    for mask in [1,2,3]:
        a=arms[mask]
        d=tp[(tp.arm==a)&(tp.channel=='canonical')&(tp.rate==64)]
        print(a,'range of peaks',d.peak.min(),d.peak.max())
if __name__=='__main__':main()
