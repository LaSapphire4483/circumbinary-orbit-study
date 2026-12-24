from orbit import *
from scipy.optimize import minimize_scalar
from scipy.ndimage import gaussian_filter1d
from scipy.interpolate import PchipInterpolator
def load(key):
    z=np.load('data/runs/'+key+'.npz')
    return z['t'], z['states']
def meanlong(xv):
    x,y,vx,vy=xv.T
    r=np.hypot(x,y)
    a=1/(2/r-(vx*vx+vy*vy)/(mu*1.03))
    k=1-r/a;l=(x*vx+y*vy)/np.sqrt(mu*1.03)
    E=np.arctan2(l,k)
    f=np.arctan2(np.sqrt(np.maximum(0.,1-k*k-l*l))*np.sin(E),np.cos(E)-np.hypot(k,l))
    return np.unwrap(np.angle((x+1j*y)*np.exp(1j*(E-l-f))))
def stats(key):
    t,q=load(key);c=config(key.split('_')[0])
    bc=q[:,:2].mean(axis=1)
    z=vec(q[:,2]-bc)
    lm=meanlong(q[:,3]-bc)
    late=t>t[-1]*.8
    n=np.polyfit(t[late]-t[late].mean(),lm[late],1)[0]
    nr=math.sqrt(mu*1.03/c['a_out']**3)
    ze=z*np.exp(-1j*lm)
    def phase(sig):
        zs=gaussian_filter1d(ze,sig) if sig else ze
        return np.unwrap(np.angle(zs**2))
    def diag(th):
        span=np.ptp(np.degrees(th[late]))
        slopes=np.diff(th[late][::10]);rev=np.sum(slopes[1:]*slopes[:-1]<0)
        return span,rev
    spans=[diag(phase(s))[0] for s in [0,5,15,30]]
    return dict(key=key,end=t[-1],n=n,n_kepler=nr,width=c['w_lib_ref']/2,emax=abs(z).max(),efin=abs(z[-1]),span=spans[0],rev=diag(phase(0))[1],span5=spans[1],span15=spans[2],span30=spans[3],a_b_end=1/(2/np.linalg.norm(q[-1,0,:2]-q[-1,1,:2])-np.linalg.norm(q[-1,0,2:]-q[-1,1,2:])**2/mu))
def shadow(job):
    key,frac,ias=job
    tag=key.split('_')[0]
    c=config(tag); t,q=load(key); k=round(frac*(len(t)-1))
    w=c['w_lib_ref']/2
    n=stats(key)['n']
    bc=q[k,:2].mean(axis=0);r=q[k,1]-q[k,0]
    b=1/(2/np.linalg.norm(r[:2])-np.linalg.norm(r[2:])**2/mu)
    # Remove outer body but keep internal relative positions and velocities, recenter.
    sim=simcart(q[k,:3],.000125,ias)
    a=np.empty((12000,4));p=sim.particles[2]
    for j in range(len(a)):
        if j:
            if ias:sim.integrate(j*.008)
            else:sim.steps(64);sim.synchronize()
        a[j]=p.x,p.y,p.vx,p.vy
    z=vec(a);tt=np.arange(len(z))*.008
    def rate(y):
        u=tt[:len(y)];ww=np.hanning(len(y));ww/=ww.sum()
        def f(x):return -abs(np.dot(y*ww,np.exp(-1j*u*x)))
        # Frequency search localized to the apsidal band. Check peak with independent phase fit.
        ft=np.fft.fft(y*ww,65536);df=2*np.pi/(.008*65536)
        lo=round(.5*n/df);hi=round(1.5*n/df)
        pk=(lo+np.argmax(abs(ft[lo:hi])))*df
        opt=minimize_scalar(f,bounds=(pk-df,pk+df),method='bounded',options={'xatol':1e-12})
        zblocks=np.average((y*np.exp(-1j*pk*u)).reshape(-1,200),axis=1,weights=np.hanning(200))
        slope=pk+np.polyfit(np.arange(len(zblocks))*1.6,np.unwrap(np.angle(zblocks)),1)[0]
        return opt.x,slope,-opt.fun
    om,slope,ef=rate(z)
    o48=rate(z[:6000])[0]
    curve=[x for x in read('nonlinearity_curve') if x['system_label'].startswith('B3_heavy' if tag=='B3' else tag) and x['disrupted']=='False']
    e,om0=map(np.asarray,zip(*[(float(x['e_free']),float(x['w_4b'])) for x in curve]))
    scale=(b/c['ab_res_4b_mean'])**c['dlnw_dlnab_4b']
    interp=PchipInterpolator(np.r_[0,e*e],np.r_[np.polyfit(e[:3]**2,om0[:3],1)[1],om0])
    r4max=scale*max(om0.max(),interp(0))
    same=scale*interp(min(e[-1],ef)**2)
    return dict(key=key,frac=frac,ias=ias,t=t[k],ab=b,ap_mean=np.average(np.hypot(a[:,0],a[:,1]),weights=np.hanning(len(z)))/(1+ef**2/2),n=n,w=w,rate=om,rate48=o48,slope=slope,e_free=ef,valid_e_max=e[-1],scaled_same_clipped=same,scaled_max=r4max,margin_W=(om-r4max)/w,offset_W=(om-n)/w,err_W=max(abs(om-o48),abs(om-slope))/w)
def write(fn,rows):
    with open('data/'+fn+'.csv','w') as f:
        out=csv.DictWriter(f,fieldnames=list(rows[0]));out.writeheader();out.writerows(rows)
if __name__=='__main__':
    keys=sorted(x.stem for x in Path('data/runs').glob('*.npz'))
    summary=list(map(stats,keys))
    write('summary',summary)
    jobs=[(k,f,False) for k in keys for f in ([0,.25,.5,.75,.9,.95,.98,.99,1] if k.startswith('I2') else [0,.5,1])]
    jobs.extend([(k,1,True) for k in keys if k.startswith('I2_00')])
    with Pool(4) as pool: rows=pool.map(shadow,jobs)
    write('shadows',rows)
    for r in rows:
        if r['frac']==1:print(r['key'],r['ias'],*[round(r[i],6) for i in ['rate','e_free','margin_W','offset_W','err_W']])
