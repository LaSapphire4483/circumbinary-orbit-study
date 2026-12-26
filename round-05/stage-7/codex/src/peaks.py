"""After scoring, test sensitivity of the peak contrast to cadence, velocity, smoothing and window."""
from maprun import *
import pandas as pd
class St(ct.Structure):
    _fields_=[(x,D) for x in 'xyuv']
field=ct.CDLL(str(Path('extra/extended.so').resolve())).field
field.argtypes=[St,D,D,I,ct.POINTER(St)];field.restype=D
P=Path('results')
contrasts=pd.read_csv(P/'pairs.csv',float_precision='round_trip')
out=[]
for row in contrasts.itertuples():
    if not (row.complete and row.eligible):continue
    ph,arc,n=row.phase,row.archive,row.n
    f=np.load(P/f'p{ph:02d}_{arc}_{n}.npz')
    q=f['states'];t=f['edge'];metrics=f['metrics']
    w=3 if arc else 1
    k=['ref','plus','minus'].index(row.member)
    jk=[k,k+2*w]; js=[3+j for j in jk]
    tor=q[:,[0,1,2]+js].copy()
    z=measures(tor)[0]
    boundary=abs(z[1:])
    for j in range(1,len(tor)):
        b=tor[j];r=b[1,:2]-b[0,:2];p=b[4]-.5*(b[0]+b[1]);dv=St()
        assert np.isfinite(field(St(*p),r@r,np.arctan2(r[1],r[0]),11,ct.byref(dv)))
        b[4,2:]+=(.5 if j==1 else 1.)*np.array([dv.x,dv.y])
    velocity=abs(measures(tor)[0][1:])
    peak=metrics[:,jk,3];smooth=np.linalg.norm(metrics[:,jk,:2],axis=-1)
    last=min([v for v in [row.base,row.off] if np.isfinite(v)]+[1e100])
    pre=t[1:]<last-1.e-7
    label='shadow' if row.member!='ref' else ('primary' if arc else 'extension')
    rec=dict(phase=ph,arc=arc,n=n,member=row.member,group=label,pre_segments=sum(pre))
    for key,x in [('sampled',peak),('edge',boundary),('kinematic_edge',velocity),('smoothed',smooth),
                  ('sampled_pre',peak[pre]),('fixed_1344',peak[:114])]:
        b,a=x.max(axis=0)
        rec[key+'_base']=b;rec[key+'_off']=a;rec[key+'_delta']=a-b
    out.append(rec)
r=pd.DataFrame(out);r.to_csv(P/'peak_pairs.csv',index=False)
for category,s in [('reference',r.query("member=='ref'")),('shadow',r.query("member!='ref'"))]:
    print(category,len(s))
    for name in [k for k in s.columns if k.endswith('_delta')]:
        d=s[name]
        print(name, 'higher',sum(d>0),'range',round(d.min(),6),round(d.max(),6),'median',round(d.median(),6))
