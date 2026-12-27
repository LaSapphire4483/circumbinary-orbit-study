"""Independent checks on schedule, field, threshold margin, and retained data."""
from timing import *
from common import St
def scalar(state,d,lb):
    z,lp,a=orb(state)
    amp=harmonics(abs(z),d/(2*a),10,1024,False)[0][-1]
    return mu*amp/a*np.cos(10*lp-2*lb-8*np.angle(z))
def gradient(p,lib):
    cm=(p[0]+p[1])/2
    rel=p[3]-cm
    dx,dy=p[1,:2]-p[0,:2]
    d=np.hypot(dx,dy);lb=np.arctan2(dy,dx)
    dw=St()
    h=lib.field(St(*rel),d*d,lb,10,20,ct.byref(dw))
    exact=scalar(rel,d,lb)
    def fd(step):
        v=[]
        for direction in np.diag(np.repeat([np.linalg.norm(rel[:2]),np.linalg.norm(rel[2:])],2)*step):
            v.append((scalar(rel+direction,d,lb)-scalar(rel-direction,d,lb))/(2*np.linalg.norm(direction)))
        return np.array(v[2:]+[-v[0],-v[1]])
    g=(4*fd(1e-5)-fd(2e-5))/3
    err=g-np.array([dw.x,dw.y,dw.u,dw.v])
    return abs(h-exact),*(np.linalg.norm(err[j:j+2])/np.linalg.norm(g[j:j+2]) for j in [0,2])
def field_check():
    rows=[];lib=libopen()
    for n in (32000,64000):
        f=path(1300,n,'base')
        if not f.exists():continue
        with np.load(f) as z:
            for i in range(5):
                p=z['states'][i//4] if i in (0,4) else z['fine'][800*i]
                dh,dx,dp=gradient(p,lib)
                rows.append(dict(n=n,midpoint=i*.25,Hdiff=dh,rel_dx=dx,rel_dp=dp))
    x=pd.DataFrame(rows)
    print(x.to_string(index=False))
    assert x[['rel_dx','rel_dp']].max().max()<1e-5
    if len(x)==10:x.to_csv('part2/force_check.csv',index=False)
def check():
    field_check()
    x=pd.read_csv('part2/events.csv')
    rows=[]
    for r in x.itertuples():
        arm,n=r.arm,r.n
        with np.load(path(1300,n,arm)) as z,np.load(path(1300,n,'base')) as b:
            q=z['states']
            t,w=ticks(arm,n)
            before=3200 if t<0 else int(t*3200//n)
            assert np.array_equal(z['fine'][:before+1],b['fine'][:before+1])
            assert np.array_equal(q[:,:3],b['states'][:len(q),:3])
            d=outer(np.concatenate([archive(9)[:1300],q]))[1][1300:]
            # Re-extract osculating elements independently of C accumulation.
            ecc,a,p10,p11=short_at(q)
            st=pd.DataFrame(z['stats'],columns=z['cols'])
            for pp,col in [(p10,'psi10'),(p11,'psi11')]:
                residual=np.angle(np.exp(1j*(np.deg2rad(np.diff(pp))-st[col].to_numpy())))
                assert abs(residual).max()<1e-8
            rows.append(dict(arm=arm,n=n,identical_samples=before+1,max_abs_deg=max(abs(d)),margin_deg=180-max(abs(d)),
                 measured_by_1385=0<=r.raw<=1385,at1385=d[85],peak_edge=1300+int(abs(d).argmax()),
                 min_e_at_edges=min(ecc),max_e_at_edges=max(ecc)))
    y=pd.DataFrame(rows)
    y.to_csv('part2/verification.csv',index=False)
    print('Through cutoff with positive margin')
    print(y[y.margin_deg>=0].to_string(index=False))
    assert (y.margin_deg>=0).tolist()==(x.raw<0).tolist()
    print('Verified',len(x),'branches')
if __name__=='__main__':check()
