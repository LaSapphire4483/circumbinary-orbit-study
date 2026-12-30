"""Post-seal native replays with original Neon C sources and fresh Python wrapper."""
from pathlib import Path
import os,numpy as np,ctypes as ct,csv,concurrent.futures as cf
V,N,L=[Path(os.environ[i]) for i in ('V','N','WORK19')]
old=V/'neon/data/states'
prev=list(sorted(old.glob('N96_?_base_*.npz')))+list(sorted(old.glob('N96_?_direct_*.npz')))
new=list(sorted((N/'data/states').glob('*.npz')))
assert (len(prev),len(new))==(20,16)
cache=os.environ['CACHE15'].encode()
u=np.array([0.3,0.3,2*np.pi/np.sqrt(.3),2*np.pi/np.sqrt(.3)])
state=np.fromfile(V/'shared/states.bin','<f8').reshape(-1,4)
vs={int(a['center']):np.array([float.fromhex(a['v_'+k]) for k in ['x','y','px','py']]) for a in csv.DictReader(open(V/'shared/pairs.csv')) if a['direction']=='direct'}
def run(f):
 with np.load(f) as z:
  n=int(z['steps_per_seg']);rc=[ct.c_int32(),ct.c_int64(),ct.c_int32(),ct.c_int64()]
  finish=[ct.byref(r) for r in rc]
  j=int(z['center'])
  if f in prev:
   fx=ct.CDLL(str(L/'n18.so')).run_cont_rk8_s18
   inp=state[int(z['offset'])//32]
   keys=['planet_edges','planet_dense','seg_guards','seg_reasons','seg_steps']
   params=[cache,ct.c_void_p(inp.ctypes.data),1720,20,n,ct.c_double(0.),ct.c_double(-1.),256]
  else:
   fx=ct.CDLL(str(L/'n19.so')).run_var_rk8_s19
   inp=state[j*33]
   fine=j>=2 and str(z['model'])=='Y'
   keys=[s+'_'+t for t in (['edges','dense','fine'] if fine else ['edges','dense']) for s in ['y','M','xi']]
   params=[cache,*[ct.c_void_p(x.ctypes.data)for x in (inp,vs[j],u)],1720,20,n,int(str(z['model'])!='Y'),256,*([1729,2,6400] if fine else [-1,0,0])]
   if not fine:finish=[None]*3+finish
  out=[np.empty_like(z[k],order='C') for k in keys]
  assert fx(*params,*[ct.c_void_p(x.ctypes.data)for x in out],*finish)==0
  result=[a.value for a in rc];assert result==[20,0,0,n*20]
  diffs=[int((x.view('u'+str(x.dtype.itemsize))!=z[k].view('u'+str(x.dtype.itemsize))).sum())for x,k in zip(out,keys)]
  return dict(stage=18 if f in prev else 19,name=f.stem,steps=result[-1],guards=result[1],changed=sum(diffs),maxabs=max(float(abs(x-z[k]).max())for x,k in zip(out,keys)))
if __name__=='__main__':
 with cf.ThreadPoolExecutor(max_workers=4) as pool,open('replay.csv','w') as h:
  for i,r in enumerate(pool.map(run,prev+new)):
   if not i:w=csv.DictWriter(h,r.keys());w.writeheader()
   w.writerow(r);h.flush()
