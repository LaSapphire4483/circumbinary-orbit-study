from common import *
from scipy.integrate._ivp import dop853_coefficients as dc
C12=dc.A[:12,:12].copy();B12=dc.B.copy()
assert len(B12)==12 and abs(B12.sum()-1)<1e-13
cases={1:(1346,1350,1354),6:(1318,1321,1325),9:(1376,1381,1385)}
groups={'base':[0,0,0],'switch':[0,1,0],'half':[0,.5,0],'no10':[1,0,0],'no12':[0,0,1]}
def run(job):
    ph,old,n,deadline=job
    lib=loadlib('rk')
    lib.stepper.argtypes=[A,I,D,A,A,A,I];lib.stepper.restype=I
    arc=archive(ph);start=cases[ph][0 if old else 1];end=start+4
    assert outer(arc)[0]==cases[ph][2]
    p=np.vstack([arc[start,:3],np.tile(arc[start,3:],(5,1))])
    q=np.empty((4*n+1,8,4));q[0]=p;cons=[]
    for l in range(4):
        assert time.monotonic()<deadline
        kick(p,H);before=constants(p)
        ret=lib.stepper(p,n,H/n,C12,B12,q[1+l*n:1+(l+1)*n],int(old))
        if ret:raise ValueError(('guard',ph,l,ret))
        cons.append(abs(constants(p)/before-1));kick(p,H);q[(l+1)*n]=p
    ds=[];traces={};dt=H/n
    for j,(arm,frac) in enumerate(groups.items()):
        if old and j:break
        seq=np.ascontiguousarray(q[:,[0,1,2,3+j]])
        z,lp,a=orb(seq[:,3]-seq[:,:2].mean(1));x,y=(seq[:,1,:2]-seq[:,0,:2]).T
        lb=np.arctan2(y,x)
        tail=seq[::n];k,d=outer(np.concatenate([arc[:start],tail]))
        vel=np.array([vcorr(lib,u,frac)for u in tail])
        k2,d2=outer(np.concatenate([arc[:start],vel]))
        record=dict(phase=ph,window='prior' if old else 'last',arm=arm,n=n,start=start,end=end,
                    hit=k,final=d[-1],vhit=k2,vfinal=d2[-1],switch_dv=np.linalg.norm(vel[0,3,2:]-tail[0,3,2:]),
                    emax=abs(z).max(),amin=a.min(),amax=a.max(),dE=np.max(cons,axis=0)[0],dL=np.max(cons,axis=0)[1],
                    end_gap=np.linalg.norm(tail[-1,3,:2]-arc[end,3,:2]) if not j else np.nan)
        for term in [10,11,12]:
            psi=np.unwrap(term*lp-2*lb-(term-2)*np.angle(z))
            record.update({f'turns{term}':(psi[-1]-psi[0])/(2*np.pi),f'step{term}':abs(np.diff(psi)).max(),
                f'range{term}':np.ptp(np.degrees(psi)),f'meanrange{term}':np.ptp(np.degrees(smooth(psi,n,dt)))})
            traces[arm+str(term)]=(psi-psi[0])[::n//1600]/(2*np.pi)
        ds.append(record)
    np.savez_compressed(f'part1/p{ph}_{"prior" if old else "last"}_{n}.npz',states=q[::n],con=cons,**traces)
    return ds
if __name__=='__main__':
    build('rk')
    limit=time.monotonic()+140
    with get_context('fork').Pool(4)as pool:
        tables=pool.map(run,[(p,o,n,limit) for o in [False,True] for n in [32000,16000] for p in cases],chunksize=1)
    x=pd.DataFrame([r for t in tables for r in t]);x.to_csv('part1/angles.csv',index=False)
    print(x[['phase','window','n','arm','turns11','hit','final','vhit']].round(5).to_string(index=False))
    print(x[['step10','step11','step12','dE','dL','end_gap','switch_dv']].max())
    print('wall s',time.monotonic()+140-limit)
