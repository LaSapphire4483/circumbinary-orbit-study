"""Alternative longitude and cumulative principal-angle increments. Also check kinematic edge scores."""
from core import *
gm=4*np.pi**2
T=json.loads(Path('inputs/v1_calibration.json').read_text())['t_end']
H=T/1500
def angle(p):
    centre=.5*(p[:,0]+p[:,1])
    x,y,u,v=(p[:,3]-centre).T
    r=np.hypot(x,y); h=x*v-y*u
    phi=np.arctan2(-u*h/gm-y/r,v*h/gm-x/r)
    X,Y,U,V=(p[:,2]-centre).T
    R=np.hypot(X,Y); F=X*V-Y*U; g=1.03*gm
    a=1/(2/R-(U**2+V**2)/g)
    k=V*F/g-X/R;l=-U*F/g-Y/R
    b=1/(1+np.sqrt(1-k*k-l*l));s=(X*U+Y*V)/np.sqrt(g*a)
    lam=np.arctan2(Y/a+l+b*s*k,X/a+k-b*s*l)-s
    return 2*(phi-lam)
def observe(ang,time):
    diff=ang[1:]-ang[:-1]
    d=np.r_[0,np.cumsum(np.arctan2(np.sin(diff),np.cos(diff)))]
    ref=np.median(d[(time>=6000)&(time<=12000)])
    deviation=np.degrees(abs(d-ref))
    onset=next((y for y,a in zip(time,deviation) if y>6000 and a>180),np.nan)
    return onset,np.max(deviation[time>6000]),np.min(abs(deviation[time>6000]-180))
def same(x,y):
    return (np.isnan(x) and np.isnan(y)) or abs(x-y)<1e-7
rows=[]
class St(ct.Structure):
    _fields_=[(x,D) for x in 'xyuv']
lib=setup(15)
lib.field.argtypes=[St,D,D,I,I,ct.POINTER(St)];lib.field.restype=D
def kinematic(q,d0,sp):
    qb=q.copy();md=0
    for i,p in enumerate(qb):
        if i<d0:continue
        cm=.5*(p[0]+p[1])
        dx,dy=p[1,:2]-p[0,:2]
        beta=np.arctan2(dy,dx);sq=dx*dx+dy*dy
        rel=St(*(p[3]-cm))
        dv=np.zeros(2)
        for k,f in zip((10,11,12),sp[:3]):
            if f==0:continue
            u=St()
            if not np.isfinite(lib.field(rel,sq,beta,k,int(sp[3]),ct.byref(u))):return None,np.nan
            dv+=f*np.array([u.x,u.y])
        p[3,2:]+=dv;md=max(md,np.linalg.norm(dv))
    return qb,md
for fn in sorted(Path('part2').glob('p[169]_*.npz')):
    z=np.load(fn)
    ph,n,k=map(int,(z['phase'],z['n'],z['first']));s=z['states']
    h=history(ph,k)
    prod=pd.read_csv('part2/events.csv',float_precision='round_trip')
    a=prod[(prod.phase==ph)&(prod.n==n)].sort_values('slot')
    for r in a.itertuples():
        j=r.slot
        q=np.concatenate([h[:k],s[:r.stop-k+1,[0,1,2,3+j]]])
        t=H*np.arange(len(q));ang=angle(q)
        raw,mx,margin=observe(ang,t)
        t2=t.copy();t2[k+1:]-=H*.5
        ang2=np.r_[ang[:k+1],2*np.angle(z['means'][:r.stop-k,j])]
        sm=observe(ang2,t2)[0]
        assert same(raw,r.raw) and same(sm,r.smooth)
        vel,md=kinematic(q,k,z['spec'][j])
        kv=observe(angle(vel),t)[0] if vel is not None else np.nan
        rows.append(dict(phase=ph,n=n,slot=j,raw=raw,smooth=sm,raw_margin=margin,velocity=kv,
               valid_velocity=vel is not None,max_dv=md,agree=vel is not None and same(raw,kv)))
    for column in ['dE','dL']:assert a[column].max()<1e-8
a=pd.DataFrame(rows)
print('events',len(a),'edge vs velocity same time',a.agree.sum(),'checked',a.valid_velocity.sum(),
      'different classification',sum(a.raw.isna()!=a.velocity.isna()),'max difference',abs(a.raw-a.velocity).max())
print('edge vs Hann different classification',sum(a.raw.isna()!=a.smooth.isna()),'max difference',abs(a.raw-a.smooth).max())
print('distance from threshold',a.raw_margin.min())
a.to_csv('part2/observer.csv',index=False)
assert len(a)==90
