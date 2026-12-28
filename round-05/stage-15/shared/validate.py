"""Grid refinement, independent Decimal invariant and force checks, and exact public sampler vectors."""
from extend import *
from model import H,tau,D,start
import json,csv,io
a=anchor();b=anchor(True)
assert a[0].tobytes()==base.anchor()[-1].tobytes()
assert b[0].tobytes()==base.anchor(True)[-1].tobytes()
assert a.shape==b.shape==(26001,3,4,2)
dense=(a-b).sum(-1)
pos=abs(dense[:,:,:2]).max()
vel=abs(dense[:,:,2:]).max()
rv=a[:,1,:2,0]-a[:,0,:2,0];dr=dense[:,1,:2]-dense[:,0,:2]
az=abs((rv[:,0]*dr[:,1]-rv[:,1]*dr[:,0])/(rv**2).sum(1)).max()
m=[D('.5'),D('.5'),D.from_float(.03)]
G=D.from_float(float(4*np.pi**2))
def dec(v):return D.from_float(float(v[0]))+D.from_float(float(v[1]))
def mat(q):return [[dec(x)for x in body]for body in q]
def kick(q,f):
    r=[x[:] for x in q]
    for j in range(4):
        scale=((H/(2*tau) if j<2 else -H/(4*tau))*f).exp()
        mean=(q[0][j]+q[1][j])/2
        for i in [0,1]:r[i][j]=mean+(q[i][j]-mean)*scale
    return r
def rad(x,y):return ((x[0]-y[0])**2+(x[1]-y[1])**2).sqrt()
def inv(q):
    E=sum(m[i]*(x[2]**2+x[3]**2)/2 for i,x in enumerate(q))
    E-=G*sum(m[i]*m[j]/rad(q[i],q[j]) for j in range(3) for i in range(j))
    L=sum(m[i]*(x[0]*x[3]-x[1]*x[2]) for i,x in enumerate(q))
    return E,L
dE=dL=kickerr=D(0)
for k in range(COUNT):
    p=mat(a[65*k+1]);s=kick(mat(a[65*k]),1)
    kickerr=max(kickerr,max(abs(i-j) for t,r in zip(p,s) for i,j in zip(t,r)))
    before=inv(p);after=inv(kick(mat(a[65*(k+1)]),-1))
    dE=max(dE,abs(after[0]/before[0]-1));dL=max(dL,abs(after[1]/before[1]-1))
assert pos<1e-17 and vel<1e-15 and az<1e-15 and max(dE,dL,kickerr)<D('1e-19')
f=io.StringIO()
out=csv.writer(f,lineterminator='\n')
out.writerow(['segment','N','i','c']+[t+str(j) for j in range(3) for t in ('x','y','vx','vy')])
cross=np.zeros(2);errs=np.zeros(2);resid=D(0)
with tempfile.TemporaryDirectory() as tmp:
    libs=[build(tmp),build(tmp,True)]
    hashes=(here/'cells.sha256').read_text().splitlines()
    for k in [0,1,49,99,149,199,249,299,349,398,399]:
        x,y=[replay(so,ar,k) for so,ar in zip(libs,[a,b])]
        assert hashlib.sha256(x).hexdigest()==hashes[k][:64]
        grid=x.view(np.float64).reshape(10240,23,6,2)
        for ix in [0,173,5120,10239]:
            p=grid[ix]
            u=D('0.612375')
            pt=[[sum(dec(p[l,2*i+j])*u**l for l in range(23))for j in range(2)]for i in range(3)]
            for i in range(3):
                for j in range(2):
                    acc=sum(dec(p[l,2*i+j])*l*(l-1)*u**(l-2) for l in range(2,23))*(10240/H)**2
                    direct=G*sum(m[r]*(pt[r][j]-pt[i][j])/rad(pt[r],pt[i])**3 for r in range(3) if i!=r)
                    resid=max(resid,abs(acc-direct))
        for n,i,c in [(96000,0,0.),(96000,43200,0.),(96000,52800,0.),(128000,57600,0.),(128000,70399,1.),(128000,127999,1.),(128000,64000,.3333333333333333)]+[(96000,int(t*95999/40),.614271931)for t in range(41)]:
            v=np.empty(12);v1=np.empty(12,dtype=np.longdouble);v2=v1.copy()
            libs[0].ep_at(x.ctypes.data,i,c,n,v.ctypes.data)
            libs[0].ep_at_ld(x.ctypes.data,i,c,n,v1.ctypes.data)
            libs[1].ep_at_ld(y.ctypes.data,i,c,n,v2.ctypes.data)
            out.writerow([START+k,n,i,c,*[z.hex() for z in v]])
            for dst,diff in [(cross,v1-v2),(errs,v-v1)]:
                dst[:]=np.maximum(dst,np.max(abs(diff).reshape(-1,2,2),axis=(0,2)))
assert resid<D('1e-14') and cross.max()<1e-15 and errs.max()<2e-14
print(json.dumps(dict(first_edge=START,last_edge=START+COUNT,checks_between_kicks=COUNT,acceleration_checks=44,checkpoints=len(a),max_position_component_au=float(pos),max_velocity_component_au_yr=float(vel),max_first_order_azimuth_rad=float(az),max_abs_kick_component=float(kickerr),max_rel_E_between_kicks=float(dE),max_rel_L_between_kicks=float(dL),max_sampled_ODE_residual_au_yr2=float(resid),probe_count=528,max_extended_grids_xy_v=cross.tolist(),max_double_vs_extended_xy_v=errs.tolist()),indent=2))
probe=here/'probes.csv'
if probe.exists():assert probe.read_text()==f.getvalue()
else:probe.write_text(f.getvalue())
