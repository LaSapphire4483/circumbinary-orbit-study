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
rows=[];near=[]
for file in sorted(Path('check').glob('*.npz')):
    a=pd.DataFrame(score(file))
    z=np.load(file);s=z['states'];k=1230
    for r in a.itertuples():
        j=r.slot;ph=r.phase
        past=history(ph,k)
        q=np.concatenate([past[:k],s[:r.stop-k+1,[0,1,2,3+j]]]);t=H*np.arange(len(q));ang=angle(q)
        raw=observe(ang,t)[0]
        t2=t.copy();t2[k+1:]-=H*.5
        ang2=np.r_[ang[:k+1],2*np.angle(z['means'][:r.stop-k,j])]
        sm=observe(ang2,t2)[0]
        assert same(raw,r.raw) and same(sm,r.smooth)
        vel,md=kinematic(q,k,z['spec'][j]);kv=observe(angle(vel),t)[0] if vel is not None else np.nan
        h=np.unwrap(ang);dh=np.degrees(h-np.median(h[(t>=6000)&(t<=12000)]))
        h2=np.unwrap(ang2);dh2=np.degrees(h2-np.median(h2[(t2>=6000)&(t2<=12000)]))
        rows.append(dict(file=file.name,phase=ph,slot=j,edge=raw,smooth=sm,velocity=kv,final_angle=dh[-1],
                         max_degrees=max(abs(dh[k:])),guard=r.fail))
        if ph==1 and j==0:
            for i in range(1450,1501):near.append(dict(edge=i,year=t[i],angle=dh[i],centre=t2[i],hann=dh2[i]))
pd.DataFrame(rows).to_csv('check/observer.csv',index=False)
pd.DataFrame(near).to_csv('check/phase1.csv',index=False)
print('Retained checks',len(rows))
print(pd.DataFrame(rows).iloc[:5].round(3).to_string(index=False))
print(pd.DataFrame(near).iloc[6:13].round(3).to_string(index=False))
