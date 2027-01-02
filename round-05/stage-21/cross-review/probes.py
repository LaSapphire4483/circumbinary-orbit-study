"""Repeat both versions of local differential tests, probe the shared ephemerides, and isolate schedule equality."""
from native import *
from raw import get,starts,rel,size
import json
sym=np.kron([[0.,1.],[-1.,0.]],np.eye(2))
for name in ['anchors.bin','finer.bin']:
    assert (ep[0]/name).read_bytes()[-192:]==(ep[1]/name).read_bytes()[:192]
b=bg256()
for e in ep:
    last=-1;err=0.;num=0
    for row in csv.DictReader((e/'probes.csv').open()):
        seg=int(row['segment'])
        if seg!=last:g=grid(seg);last=seg
        x=np.zeros(12);k21.probe_ep_double_s21(p(g),int(row['i']),D(float(row['c'])),int(row['N']),p(x))
        ref=np.array([float.fromhex(a)for a in list(row.values())[4:]])
        assert same(x,ref)
        num+=1
    print(e.name,e.parent.name,num)
errs=[]
for j in range(20):
    g=grid(1720+j);y=np.empty((256,12))
    for i in range(256):k21.probe_ep_double_s21(p(g),i+1,D(0),256,p(y[i]))
    errs.append([abs(y[:-1]-b[j*256+1:(j+1)*256].reshape(-1,12)).max(),abs(y[-1]-b[(j+1)*256].ravel()).max()])
print('Interior and high-word endpoint deviations',np.max(errs,axis=0))
s=k21.probe_schedule_dw10_s21;s.restype=D
for n in [96000,128000]:
    maxerr=0
    for idx in [0,1,9,10,11,19]:
        for k in [0,int(.45*n)-1,int(.45*n),int(.477*n),int(.50*n),int(.55*n)-1,int(.55*n),n-1]:
            for t in C:
                f=lambda m,a:-s(m,D(a),idx,k,D(t),n)
                u=idx+(k+t)/n
                def r(x):return .5*(1-np.cos(math.pi*np.clip((x-.45)/.1,0,1)))
                assert f(0,1)==f(1,1)+f(2,1)
                maxerr=max(maxerr,abs(f(1,1)-r(u)+r(u-10)),abs(f(2,1)-r(u-10)),*[abs(f(0,l)-l*r(u))for l in np.array([0,1,4,8,16,24,32])/32])
    print(n,'schedule difference',maxerr)
def flow(v,lam,ver):
    u=np.zeros(4);m=np.zeros((4,4));aux=np.zeros_like(m)
    args=[p(anchors[0]),p(v),D(-lam),D(-1),p(units),p(u),p(m)]
    if ver==20:k20.probe_rhs_jac_s20(*args,p(aux))
    else:k21.probe_rhs_jac_s21(*args)
    return u,m
records=[]
for sid in starts:
    for l in [0.,.5,1.]:
        x=get(sid)[0]
        y,j=flow(x,l,21);z,m=flow(x,l,20)
        # Use positive zero for the unremoved case too, irrespective of signed-zero representation.
        mat=j*(units[:,None]/units[None,:])
        err=size(mat.T@sym+sym@mat)
        fd=np.empty_like(j)
        for ii,v in enumerate(np.eye(4)*units*1e-4):
            val=lambda r:flow(x+r*v,l,21)[0]
            fd[:,ii]=(8*(val(1)-val(-1))-(val(2)-val(-2)))/12e-4/units
        records.append(dict(id=sid,lam=l,frozen=sid in ['j0_ref','j1_ref','j2_ref','j3_ref','j3_mL+','j3_w-'],rhs_abs=abs(y-z).max(),J_abs=abs(j-m).max(),rhs_rel=rel(y,z),J_rel=rel(j,m),sym_abs=err,sym_rel=err/size(mat),fd=rel(j,fd)))
a=save('B_probe',records)
print(a[a.frozen].drop(columns=['id','frozen','lam']).max().to_dict());print('failure counts absolute', (a[a.frozen][['rhs_abs','J_abs','sym_abs']]>=np.array([1e-14,1e-14,1e-13])).sum())
print('48 fd max',a.fd.max())
