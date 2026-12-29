"""Post-score diagnostics. Only use existing samples. No integration or change to P1–P4."""
from analyze import *
from scipy.signal import fftconvolve
def main():
    lib=library()
    c=pd.read_csv('cadences.csv',float_precision='round_trip');dw=pd.read_csv('durations.csv',float_precision='round_trip')
    shifts=[];envelope=[];tapers=[];coarse=[];special=[]
    for arm in arms[:2]:
        start,count,m=spec[arm]
        bg=dense_bg(lib,start,count,m)
        for n in ns:
            info,a,v,d,dv,e,axis,peri,ell=prepare(lib,arm,n,bg)
            t=start+np.arange(len(d))/m
            for obs,y in [('canonical',d),('velocity',dv)]:
                key=dict(arm=arm,n=n,observer=obs)
                if obs=='canonical': weight=e
                else:
                    st=raw(arm,n)
                    x=np.vstack((st['state'][0],st['dense'].reshape(-1,4)))
                    weight=elements(velocities(lib,x,bg,arm)-bg[:,:2].mean(axis=1),mu)[0]
                assert min(weight)>0
                sel=lambda z:z[(z.arm==arm)&(z.n==n)&(z.observer==obs)&(z.filter_P0==0)]
                counts=sel(c).set_index('rate')
                j,r=status(y)
                assert j[0]>0 and len(r)+1==len(j) and np.all(r<j[1:]) and len(r)==counts.loc[m,'returns']
                old=sel(dw);old=old[old.rate==64]
                for q in old.itertuples():
                    lo=round((q.back-start)*m);hi=round((q.exit-start)*m)
                    ii=np.arange(lo,hi,m//64);assert np.all(abs(y[ii])<=180) and abs(y[hi])>180
                    visits=np.searchsorted(r,ii,'right')-1
                    first=visits[0];last=visits[-1]
                    fails=np.sum(abs(y[ii[0]:ii[-1]+1])>180)
                    coarse.append(dict(**key,back64=q.back,exit64=q.exit,points64=q.samples,visits_between_hits=last-first+1,hidden_outside_points=fails,
                    first_resolved_back=t[r[first]],next_exit=t[j[first+1]],first_visit_lo_days=(j[first+1]-1-r[first])*H/m*365.25,first_visit_hi_days=(j[first+1]+1-r[first])*H/m*365.25))
                for rate in [64,2000,8000,16000,32000]:
                    jump=m//rate; rr=[]
                    for shift in range(jump):
                        i,k=status(y[shift::jump]);assert len(i)>0 and i[0]>0 and len(k)==len(i)-1
                        rr.append(len(k))
                    assert counts.loc[rate,'returns']==rr[0]
                    shifts.append(dict(**key,rate=rate,offsets=jump,aligned=rr[0],min=min(rr),max=max(rr),median=np.median(rr),
                       histogram=' '.join('%d=%d'%(q,rr.count(q))for q in sorted(set(rr)))))
                for width in [1,5]:
                    _,h=boxcar(y,m,width)
                    w=np.hanning(2*h+1);w/=w.sum()
                    u=t[h:-h]
                    for kind in ('Hann','ecc-Hann'):
                        z=y if kind=='Hann' else weight*np.exp(.5j*np.deg2rad(y))
                        f=fftconvolve(z,w,mode='valid')
                        if kind=='Hann':
                            b=f;mag=None
                        else:
                            b=2*np.rad2deg(np.unwrap(np.angle(f)));b+=720*round((y[h]-b[0])/720)
                            mag=min(abs(f));assert mag>0
                        ix=np.flatnonzero(abs(abs(b)-180)<1)
                        err=max(abs(f[i]-w@z[i:i+len(w)])for i in ix)
                        assert err<1e-9
                        g,ev,_=samples(u,b,key)
                        tapers.append(dict(**g,width=width,kind=kind,points=len(w),min_vector=mag,conv_check=err,
                         last_slope=slope(u[u>=start+3],b[u>=start+3])))
                if obs=='canonical':
                    for k in range(4):
                        ii=slice(k*m+1,(k+1)*m+1)
                        envelope.append(dict(arm=arm,n=n,end=start+k+1,mean_angle=y[ii].mean(),mean_e=e[ii].mean(),mean_a=axis[ii].mean(),
                           min_angle=min(y[ii]),max_angle=max(y[ii]),inside=(abs(y[ii])<=180).mean()))
                    for i in np.flatnonzero(abs(t-1423.046875)<.004) if arm=='drop10'else []:
                        special.append(dict(n=n,t=t[i],angle=y[i],physical=dv[i],e=e[i],a=axis[i]))
    save('offsets-extra',shifts)
    save('coarse-extra',coarse)
    save('filters-extra',tapers);save('means-extra',envelope);save('detail-extra',special)
    print('Post-score diagnostics from sealed samples verified')
if __name__=='__main__':main()
