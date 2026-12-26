"""Exploratory paired reconstruction of Stage 4 observational copies."""
from run5 import *
import pandas as pd
from scipy.interpolate import CubicSpline
lib.block.argtypes=[arr,ct.c_double,ct.c_int,ct.c_int,ct.c_int,arr]
lib.block.restype=ct.c_int
root=Path(os.environ['S4'])/'neon/data'
summ=pd.read_csv(root/'s4_p7_unrenorm_summary.csv')
def track(z,i,n,kick):
    p=np.empty((10,4))
    for j,label in enumerate(['s1','s2','out','p']):
        p[j]=[z['p'+f+'_inert' if j==3 else label+'_'+f][i] for f in ['x','y','vx','vy']]
    p[4:]=p[3]
    def adjust(f):
        center=(p[0]+p[1])*.5
        p[:2]=center+(p[:2]-center)*[f,f,f**-.5,f**-.5]
    span=z['t_yr'][i+1]-z['t_yr'][i]
    traj=[(p[3]-.5*(p[0]+p[1]))[None,:]]
    epochs=[np.array([0.])]
    for j,(dur,ns) in enumerate([(span,4000),(20-span,1200)]):
        if kick:adjust(z['kick_scales_half'][i+j])
        steps=n if not j else (n//32000)*9600
        out=np.empty((ns,6,4))
        assert lib.block(p,dur/steps,steps,ns,0,out)==0
        traj.append(out[:,3]-(out[:,0]+out[:,1])*.5)
        epochs.append((span if j else 0.)+dur*np.arange(1,ns+1)/ns)
        if not j and kick:adjust(z['kick_scales_rem'][i])
    # Map to 0.004 yr before computing both variants identically.
    X=CubicSpline(np.concatenate(epochs),np.vstack(traj))(np.arange(5001)*.004)
    x=X[:,0]+1j*X[:,1];v=X[:,2]+1j*X[:,3]; r=abs(x)
    ev=(v.imag-1j*v.real)*(x.conj()*v).imag/mu-x/r
    a=np.unwrap(np.angle(x))/(2*np.pi)
    assert np.all(np.diff(a)>0)
    grid=np.arange(np.ceil(a[0]),np.floor(a[-1]))[:,None]+np.arange(180)/180
    prof=CubicSpline(a,r)(grid).mean(axis=0)
    return ev.mean(),r.mean(),prof
def single(tag):
    z=[dict(np.load(root/'timeseries'/f's4_p7_{tag}_{a}.npz')) for a in ['ref','plus1e10','minus1e10']]
    rows=[]
    for i in z[0]['cp_seg_indices']:
        t=z[0]['t_yr'][i]
        if t<14990 or t>21200: continue
        for n in [32000,64000]:
            for kick in [False,True]:
                f=[track(b,i,n,kick) for b in z]
                for j,sg in [(1,1),(2,-1)]:
                    cut=summ[(summ.group=='4body_'+tag)&(np.sign(summ.pert)==sg)].earlier_unlock_yr.iloc[0]
                    e,g=abs(f[j][0]-f[0][0]),abs(f[j][1]-f[0][1])
                    G=np.sqrt(np.mean((f[j][2]-f[0][2])**2))
                    rows.append(dict(case=tag,sign=sg,t=t,n=n,kicks=kick,cut=cut,complete_before=t+20<cut,de=e,dag=g,dr=G,B1=e>.005,B2=G>.002 and g>.0001))
    print(tag,len(rows),flush=True)
    return rows
if __name__=='__main__':
    assert time.time()<float((d/'start.txt').read_text())+630
    out=[]
    for tag in ['whfast_dt','whfast_dt2','ias15']:out.extend(single(tag))
    df=pd.DataFrame(out); df.to_csv(d/'burst.csv',index=False)
    for label,g in [('start',df[df.t<df.cut]),('complete',df[df.complete_before])]:
        verdict=g.groupby(['case','sign','n','kicks'])[['B1','B2']].any()
        print(label,verdict.groupby(['n','kicks']).sum())
        verdict.to_csv(d/f'burst_{label}.csv')
