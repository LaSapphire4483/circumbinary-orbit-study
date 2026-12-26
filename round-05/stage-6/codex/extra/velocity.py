"""Check whether the velocity correction changes outer event classification."""
import sys;sys.path.insert(0,'src')
from score import *
class St(ct.Structure):
    _fields_=[(name,ct.c_double) for name in 'xyuv']
so=ct.CDLL(str(Path('extra/extended.so').resolve()))
so.field.argtypes=[St,ct.c_double,ct.c_double,ct.c_int,ct.POINTER(St)]
so.field.restype=ct.c_double
for folder in sys.argv[1:]:
    rows=[]
    for file in sorted(Path(folder).glob('*.npz')):
        f=np.load(file);q=f['states'];n=int(f['n']);name=str(f['source']);a=q.copy()
        z=np.load('inputs/'+name+'.npz')['states']
        for i,allp in enumerate(q):
            cm=(allp[0]+allp[1])*.5
            r=allp[1,:2]-allp[0,:2]
            ramp=[0,.5,1][min(2,i)]
            for j in range(6,15):
                w=St();coef=[.5,1.,1.1][j//3-2]*ramp
                val=so.field(St(*(allp[j]-cm)),r@r,np.arctan2(r[1],r[0]),10 if j>=12 else 11,ct.byref(w))
                assert np.isfinite(val)
                a[i,j,2:]+=coef*np.array([w.x,w.y])
        history=np.tile(measures(z[:1230])[0],4)
        raw,vel=[unlock(np.vstack([history,measures(x)[0]]),np.arange(1230+len(x))*H) for x in [q,a]]
        drift=np.max(np.linalg.norm(q[:,3:,2:]-a[:,3:,2:],axis=2),axis=0)
        for j in range(12):
            rows.append(dict(seed=name,n=n,sign=['ref','plus','minus'][j%3],arm=['direct','half','off','sham'][j//3],
                        canonical=raw[j],kinematic=vel[j],peak_delta_v=drift[j]))
    d=pd.DataFrame(rows)
    d.to_csv(Path(folder)/'velocities.csv',index=False)
    print(folder,d.groupby('arm').agg(canonical=('canonical','count'),kinematic=('kinematic','count'),max_dv=('peak_delta_v','max')))
    print('mismatches',sum(d.kinematic.isna()!=d.canonical.isna()),'max timing difference',abs(d.kinematic-d.canonical).max())
