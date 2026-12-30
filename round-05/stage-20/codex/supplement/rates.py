"""Post hoc signed rate budget, evaluated only on the archived Y trajectory."""
from engine import *
def tide(r,mass):
    u=r/norm(r)[:,None]
    return (mu*mass/norm(r)**3)[:,None,None]*(3*u[:,:,None]*u[:,None,:]-np.eye(2))
def rates(rows,n,rate,ix,y,g):
    bg=np.empty((len(y),3,4));d=y[:,12:16];full=np.empty_like(d)
    for k,i0 in enumerate(ix):
        L.probe(address(g),int(i0*(n//rate))-1,1.,n,address(bg[k]))
        p=np.zeros((6,4));p[0]=y[k,:4];p[5]=d[k]*units;f=np.empty_like(p)
        assert L.sample(address(p),address(bg[k]),1,0.,address(f))==0
        full[k]=f[5]/units
    rel=y[:,:4]-bg[:,:2].mean(1);r=rel[:,:2]
    theta=np.unwrap(np.arctan2(r[:,1],r[:,0]))
    central=tide(r,1.)
    binary=sum(tide(y[:,:2]-bg[:,i,:2],.5)for i in range(2))-central
    outer=tide(y[:,:2]-bg[:,2,:2],.03)
    parts=np.zeros((len(y),5,4))
    parts[:,0,:2]=d[:,2:]*units[2]/units[0]
    for k,mat in enumerate((central,binary,outer),1):
        parts[:,k,2:]=(mat@d[:,:2,None])[:,:,0]*units[0]/units[2]
    parts[:,4]=full-parts[:,:4].sum(1)
    rate_day=2*(d[:,None,:]*parts).sum(axis=-1)/365.25
    total=rate_day.sum(1)
    h=H*365.25/rate;G2=norm(d)**2
    # Indices fixed by the primary table. Native clipped segment contains both troughs.
    v=read('features.csv');v=v[(v.center==3)&(v.n==n)&(v.rate==rate)]
    idx=lambda lab:int(v[v.role==lab].i.iloc[0])-int(ix[0])
    left,peak,right=map(idx,('closest','peak','minimum'))
    assert 0<left<peak<right<len(y)-1
    for lab,l,r0 in [('rise',left,peak),('fall',peak,right),('net',left,right)]:
        s=slice(l,r0+1);q=rate_day[s];tau=np.trapezoid(q,dx=h,axis=0)
        actual=G2[r0]-G2[l];slope=(G2[l+1:r0+2]-G2[l-1:r0])/(2*h)
        row=dict(n=n,rate=rate,leg=lab,days=(r0-l)*h,longitude_deg=np.degrees(theta[r0]-theta[l]),gain2_delta=actual,integral=tau.sum(),
            error=tau.sum()-actual,error_rel=abs((tau.sum()-actual)/actual),slope_rel=norm(total[s]-slope)/norm(slope))
        for name,t,val in zip(['kinematic','monopole','binary','outer','correction'],q.T,tau):
            row[name]=val;row[name+'_abs']=np.trapezoid(abs(t),dx=h)
        rows.append(row)
g=grid(1729);rows=[]
for n in (96000,128000):
    with np.load(f'raw/pair_3_{n}.npz')as z:
        for rate,k in [(32000,'common'),(n,'native')]:
            off=rate*23//100;end=rate*29//100
            ix=np.arange(off,end+1)
            v=z[k][ix] if k=='common' else z[k][:len(ix)]
            rates(rows,n,rate,ix,v,g)
f=save('supplement/budget',rows)
print(f[['n','rate','leg','longitude_deg','gain2_delta','error_rel','slope_rel','kinematic','monopole','binary','outer','correction']].to_string(index=False))
