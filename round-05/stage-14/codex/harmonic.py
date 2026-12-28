"""Sparse phase and amplitude on the same prescribed background as the integration."""
from analyze import *
from initial_observer import elements
def samples(lib,q,b,k):
    pos=q-b[:,:2].mean(axis=1)
    x,y,u,v=pos.T
    r=np.hypot(x,y)
    a=1/(2/r-(u*u+v*v)/mu)
    e,peri,lam=elements(pos,mu)
    dx,dy=(b[:,1,:2]-b[:,0,:2]).T
    psi=k*(lam-peri)+2*(peri-np.arctan2(dy,dx))
    h=(dx**2+dy**2)/(4*a*a)
    de,dh=D(),D()
    B=np.array([lib.envelope(z,g,ct.byref(de),ct.byref(dh),k,20) if z>=1e-14 else 0.
                for z,g in zip(e**2,h)])
    amp=mu/a*B
    assert np.isfinite(amp).all()
    psi[e<1e-7]=np.nan
    return e,psi,amp
def main():
    build('flow');lib=loadlib('flow')
    lib.envelope.argtypes=[D,D,ct.POINTER(D),ct.POINTER(D),I,I];lib.envelope.restype=D
    ar=anchor()[... ,0]
    # Each leg is the official edge followed by internal starts at 0,...,63/64.
    # Its right observations align with internal starts 1..63 and the NEXT official edge.
    j=65*np.arange(200)[:,None]+np.arange(2,66)[None,:]
    assert np.array_equal(ar[j[:,-1]],bg[1:])
    events=pd.read_csv('events.csv')
    first=min([int(events.stop.min())+1]+[int(x) for x in events['T'] if x>0])
    windows=[('early',1321),('mid',1361),('late',1381),('pre',first-1)]
    records=[];blocks=[]
    for arm in arms:
        for n in ns:
            dat=np.load(f'data/{arm}_{n}.npz')
            dense=dat['dense'][...,0];m=len(dense)
            assert np.array_equal(dat['state'][1:,:,0],dense[:,-1])
            # Exclude the fading segment. The following segments have constant retained weights.
            if m<2:continue
            b=ar[j[1:m]].reshape(-1,3,4)
            q=dense[1:].reshape(-1,4)
            for k in (10,11):
                keep=1-masks[arm][k-10]
                e,p,A=samples(lib,q,b,k)
                assert len(A)==64*(m-1)
                theta=np.exp(1j*p)
                # Quantities for removed harmonics refer to the formal potential before masking.
                for t in range(m-1):
                    sl=slice(64*t,64*(t+1))
                    blocks.append(dict(arm=arm,n=n,k=k,retained=keep,left=1301+t,
                         mean_amp=np.mean(A[sl]),median_amp=np.median(A[sl]),
                         mean_cos=np.nanmean(theta[sl].real),mean_sin=np.nanmean(theta[sl].imag),
                         e_min=min(e[sl]),missing=np.isnan(p[sl]).sum()))
                for tag,edge in windows:
                    if edge>events.stop.min() or edge<=1301:continue
                    for stride in (1,2):
                        sl=slice(stride-1,(edge-1301)*64,stride)
                        assert len(theta[sl])==(edge-1301)*64//stride
                        R=np.nanmean(theta[sl])
                        records.append(dict(arm=arm,n=n,window=tag,from_exclusive=1301,through=edge,
                              samples_per_H=64//stride,k=k,retained=keep,count=len(p[sl]),
                              missing=np.isnan(p[sl]).sum(),e_min=np.min(e[sl]),mean_amp=np.mean(A[sl]),
                              median_amp=np.median(A[sl]),strength_after_mask=keep*np.mean(A[sl]),
                              resultant=abs(R),phase_deg=np.degrees(np.angle(R))))
    pd.DataFrame(records).to_csv('harmonics.csv',index=False)
    pd.DataFrame(blocks).to_csv('phase-segments.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    print(len(records),'window diagnostics,',len(blocks),'segment diagnostics')
if __name__=='__main__':main()
