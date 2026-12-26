"""Clock is in years. All trials share the pre-intervention event definitions."""
import sys;sys.path.insert(0,'src')
from run import *
import pandas as pd
def unlock(w,t):
    theta=np.unwrap(np.angle(w*w),axis=0)
    c=np.median(theta[(t>=6000)&(t<=12000)],axis=0)
    q=(abs(theta-c)>np.pi)&(t[:,None]>6000)
    return np.where(q.any(axis=0),t[np.argmax(q,axis=0)],np.nan)
def evaluate():
    events=[];series=[];runs=[]
    for f in sorted(Path(sys.argv[1]).glob('*_*_*.npz')):
        d=np.load(f);name=str(d['source']);n=int(d['n']);step=int(d['stride']);st=int(d['first'])
        arch=np.load('inputs/'+name+'.npz'); x=arch['states']; b=d['states']; k=len(b)-1
        print(name,n,step,str(d['finish']),k)
        if k==0:continue
        delta=np.max(abs(b[:,:6]-x[st:st+len(b)])) if n==arch['n'] else np.nan
        print('baseline maximum component error',delta)
        runs.append(dict(seed=name,n=n,stride=step,matched_error=delta,status=str(d['finish']),steps=k,
            max_iter_error=d['err'][0],sec=float(d['elapsed'])))
        past=np.tile(measures(x[:st+1])[0],4)
        w=measures(b[1:])[0]
        combined=np.vstack([past,w]);etime=np.arange(len(combined))*H
        raw=unlock(combined,etime)
        m=d['measure']; ec=m[:,:,0]+1j*m[:,:,1]
        smooth=unlock(np.vstack([past,ec]),np.r_[etime[:st+1],(st+.5+np.arange(k))*H])
        # Cycle count on the unwrapped high-cadence combination, using continuity from one segment to the next.
        directpsi=np.unwrap(m[:,:,3],axis=0)
        pred=.5*(m[1:,:,4]+m[:-1,:,4])*H-9*np.angle(ec[1:]/ec[:-1])
        jump=np.diff(m[:,:,3],axis=0)
        psi=np.vstack([m[0,:,3],m[0,:,3]+np.cumsum(jump+2*np.pi*np.rint((pred-jump)/(2*np.pi)),axis=0)])
        for j in range(12):
            meta=dict(seed=name,n=n,stride=step,sign=['ref','plus','minus'][j%3],arm=['direct','half','off','sham'][j//3])
            events.append(dict(**meta,raw=raw[j],smooth=smooth[j],final_e=abs(w[-1,j]),final_smooth=abs(ec[-1,j]),
                preexisting=raw[j]<=st*H,turns_est=(psi[-1,j]-psi[0,j])/(2*np.pi),peak_e=m[:,j,5].max(),duration=k*H))
            for i in range(k):
                series.append(dict(**meta,t=(i+st+.5)*H,rot_re=ec[i,j].real,rot_im=ec[i,j].imag,a=m[i,j,2],
                    psi_est=psi[i,j],freq=m[i,j,4],e_max=m[i,j,5]))
    e=pd.DataFrame(events)
    pd.DataFrame(series).to_csv(sys.argv[1]+'/segments.csv',index=False)
    pd.DataFrame(runs).to_csv(sys.argv[1]+'/control.csv',index=False)
    e.to_csv(sys.argv[1]+'/events.csv',index=False)
    print(e.groupby(['arm','n'])[['raw','smooth','final_e']].agg(['min','max','count']).to_string())
    for mode in ['raw','smooth']:
        a=e.pivot(index=['seed','n','stride','sign'],columns='arm',values=mode)
        print(mode);print(a.round(1).to_string())
        for key in ['off','half','sham']:a[key+'_shift']=a[key]-a.direct
        a.to_csv(sys.argv[1]+'/'+mode+'.csv')
if __name__=='__main__':evaluate()
