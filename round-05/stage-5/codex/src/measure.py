"""All segment fits use the same binary-relative frame at each instant.
Dense states are sampled right before the closing half-kick (barycenter unchanged)."""
from pathlib import Path
import numpy as np,pandas as pd,json,sys,time
from multiprocessing import Pool
v=Path('results'); c=json.loads(Path('inputs/v1_calibration.json').read_text())
H=c['t_end']/1500;mu=4*np.pi**2; A=c['a_p_res']
a=2*np.pi*np.arange(64)/64
az=np.stack([np.ones(64),np.cos(a),np.sin(a)])
def measure(name):
    begin=time.time()
    u=np.load(v/(name+'.npz'))
    assert str(u['status'])=='finished'
    x=np.load(v/(name+'.npy'),mmap_mode='r')
    assert np.isfinite(x).all()
    assert np.max(abs(x[:,-1,3:]-u['states'][1:,3:6]))<1e-13
    rows=[]
    for start in range(0,1500,20):
        for n in sorted({x.shape[1],1600}):
            stride=x.shape[1]//n
            y=x[start:start+20,stride-1::stride]
            t=H*(np.arange(start,start+20)[:,None]+np.arange(1,n+1)/n)
            ctr=(y[:,:,0]+y[:,:,1])*.5
            o=y[:,:,2]-ctr
            w=o[:,:,0]+1j*o[:,:,1]
            rot=np.exp(-1j*t*c['n_out']) if name=='kepler' else np.conj(w)/abs(w)
            state=y[:,:,3:]-ctr[:,:,None,:]
            R=state[:,:,:,0]+1j*state[:,:,:,1]; V=state[:,:,:,2]+1j*state[:,:,:,3]
            rad=abs(R); unit=R/rad
            phi=unit*rot[:,:,None]
            Z=(V.imag-1j*V.real)*(R.conj()*V).imag/mu-unit
            assert abs(Z).max()<.9
            E=np.angle((R*np.conj(Z)).real/rad+abs(Z)**2+1j*np.sqrt(1.-abs(Z)**2)*(R*np.conj(Z)).imag/rad)
            ell=E-abs(Z)*np.sin(E)+np.angle(Z)
            diff=np.exp(1j*(ell[:,:,1:]-ell[:,:,:1]))
            D=abs(R[:,:,1:]-R[:,:,:1])
            for mode in ['full','half']:
                weight=np.hanning(n) if mode=='full' else np.pad(np.hanning(n//2),n//4)
                weight=weight/weight.sum()
                def avg(x):return np.einsum('i,bij->bj',weight,x)
                b=phi.real;f=phi.imag
                x1=avg(b);y1=avg(f);xx=avg(b*b);xy=avg(b*f)
                mat=np.stack((np.ones_like(x1),x1,y1,x1,xx,xy,y1,xy,1-xx),axis=-1).reshape(20,3,3,3)
                target=np.stack((avg(1/rad),avg(b/rad),avg(f/rad)),axis=-1)
                co=np.linalg.solve(mat,target[...,None])[...,0]
                fit=1/(co@az)
                G=np.sqrt(np.mean((fit[:,1:]-fit[:,:1])**2,axis=-1))/A
                rz=avg(Z*rot[:,:,None]); dvec=abs(rz[:,1:]-rz[:,:1])
                rg=avg(rad)/(1+.5*abs(rz)**2)
                err=np.sqrt(avg((rad-1/(co[:,None,:,0]+b*co[:,None,:,1]+f*co[:,None,:,2]))**2))/A
                med=np.median(D[:,weight>0,:],axis=1)
                dl=np.angle(avg(diff)); mid=H*(np.arange(start,start+20)+.5)
                for j in range(20):
                    for k,sign in enumerate(['+','-']):
                        rows.append(dict(case=name,n=n,window=mode,sign=sign,segment=start+j,year=mid[j],D=med[j,k],G=G[j,k],delta_lambda_rad=dl[j,k],delta_vector=dvec[j,k],delta_rg=abs(rg[j,0]-rg[j,k+1]),fit_rms_ref=err[j,0],fit_rms_shadow=err[j,k+1],e_ref=abs(rz[j,0]),e_shadow=abs(rz[j,k+1]),rg_ref=rg[j,0],rg_shadow=rg[j,k+1]))
    a=pd.DataFrame(rows)
    a.to_csv(v/f'{name}.csv',index=False)
    print(name,len(a),time.time()-begin,flush=True)
if __name__=='__main__':
    with Pool(2) as p:p.map(measure,['p0_32000','p0_64000','p15_32000','p15_64000'])
