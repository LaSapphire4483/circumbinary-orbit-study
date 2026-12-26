"""All scores here are diagnostics after opening the primary results."""
from run import *
import pandas as pd
labels=['direct','half','off','sham']
def examine(folder):
    p=Path(folder);d=pd.read_csv(p/'events.csv')
    each=pd.read_csv(p/'control.csv')
    stop=int(each.steps.min())+1230
    print(folder,stop,stop*H,len(d), 'partial',sum(each.status!='ok'))
    assert len(d)==48 and not d.preexisting.any() and (each.matched_error.dropna()==0).all()
    counts=[]
    for limit in sorted({stop,1418}):
        for arm,q in d.groupby('arm'):
            rr=(q.raw<=limit*H);ss=(q.smooth<=limit*H)
            counts.append(dict(end_segment=limit,year=limit*H,arm=arm,raw_count=int(sum(rr)),smooth_count=int(sum(ss)),
                common=int(sum(rr&ss)),n=len(q),first=q.raw[rr].min(),last=q.raw[rr].max()))
    print(pd.DataFrame(counts).to_string(index=False))
    pd.DataFrame(counts).to_csv(p/'counts.csv',index=False)
    summary=[];curves=[]
    for f in sorted(p.glob('*.npz')):
        z=np.load(f);name=str(z['source']);n=int(z['n']);stride=int(z['stride'])
        x=z['states'];m=z['measure']
        source=np.load(f'inputs/{name}.npz')['states']
        if folder=='extra/completion':
            original=np.load(Path('results')/f.name)
            assert np.array_equal(x[:len(original['states'])],original['states'])
        if folder=='extra/cadence':
            original=np.load(Path('extra/completion')/f.name.replace('_8.npz','_4.npz'))
            k=min(len(x),len(original['states']))
            assert np.array_equal(x[:k,:6],original['states'][:k,:6])
        b=x[:,1]-x[:,0]; eb,lb,ab=orb(b);beta=np.arctan2(b[:,1],b[:,0])
        phi=np.angle(np.exp(2j*(beta-lb)))
        w0=measures(source[:1231])[0]; t0=np.arange(1231)*H
        w1=m[:,:,0]+1j*m[:,:,1];t1=(np.arange(len(m))+1230.5)*H
        theta=np.unwrap(np.angle(np.vstack((np.tile(w0,4),w1))**2),axis=0)
        center=np.median(theta[:1231][(t0>=6000)&(t0<=12000)],axis=0)
        u=np.degrees(theta[1231:]-center)
        early=t1<=19500
        # Estimate shift of mean precession on the first ~430 yr using rotating eccentricity.
        pre=np.polyfit(t1[early],np.deg2rad(u[early])/2,1)[0]
        # Off-resonance check for the sham via d(10 lambda_p -2 phi_b -8 varpi) at the archived starts.
        for i in range(12):
            key=dict(seed=name,n=n,sign=['ref','plus','minus'][i%3],arm=labels[i//3])
            summary.append(dict(**key,max_binary_e=max(abs(eb)),peak_binary_arg_diff=max(abs(phi)),min_rot_e=min(abs(w1[:,i])),
                max_abs_outer_deg=max(abs(u[:,i])),early_dpre_pct=100*(pre[i]-pre[i%3])/cal['n_out'],
                early_da_pct=100*(m[early,i,2].mean()/m[early,i%3,2].mean()-1),
                terminal_abs_w=abs(w1[-1,i]),early_peak_theta_deg=max(abs(u[early,i]))))
            for j,yr in enumerate(t1):
                curves.append(dict(**key,t=yr,outer_deg=u[j,i],rot_e=abs(w1[j,i]),mean_a=m[j,i,2]))
    stats=pd.DataFrame(summary);stats.to_csv(p/'diagnostics.csv',index=False)
    pd.DataFrame(curves).to_csv(p/'angles.csv',index=False)
    print(stats.groupby('arm').agg(min_e=('min_rot_e','min'),max_eb=('max_binary_e','max'),
        max_angle_err=('peak_binary_arg_diff','max'),max_pre_pct=('early_dpre_pct',lambda v:abs(v).max()),
        max_da_pct=('early_da_pct',lambda v:abs(v).max()),peak_angle=('max_abs_outer_deg','max')).to_string())
if __name__=='__main__':
    for path in sys.argv[1:]:examine(path)
