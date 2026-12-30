"""Only the frozen Neon C kernel, with new call and byte comparison code."""
from common import *
import concurrent.futures as cf
lib=ct.CDLL(str(W/'kernel.so'))
def raw(a):return ct.c_void_p(address(a))
def run(arg):
    j,n,k=arg
    data=getfile(j,n,k)
    t,normal,alpha,b=coeff(j,'N')
    head=[str(cache[1]).encode(),*map(raw,[base[j],v0[j],t,normal]),ct.c_double(b),ct.c_double(alpha),raw(units),1720,20,n]
    guard=[ct.c_int32(),ct.c_int64(),ct.c_int32(),ct.c_int64()]
    if k==3:
        fun=lib.run_twopath_rk8_s20;keys=['edges_80','dense_48'];args=[ct.c_double(0.),ct.c_double(1.),256]
    else:
        fun=lib.run_var_rk8_s20;keys=[s+'_'+r for r in ['edges','dense']for s in ['y','M','xi']]
        dense=k==0 and j>=2
        args=[ct.c_double(.5*k),256,int(dense),32000,23*n//100,29*n//100,95*n//100,101*n//100]
        if dense:keys+=['fine32k_yABD','win1_yABD','win2_yABD']
    buf=[np.empty_like(data[key],order='C')for key in keys]
    outputs=list(map(raw,buf))+([None]*3 if len(keys)==6 else [])
    res=fun(*head,*args,*outputs,*map(ct.byref,guard))
    assert res==0 and [x.value for x in guard]==[20,0,0,20*n]
    nb=[bits(x,data[y])for x,y in zip(buf,keys)]
    return dict(**lab(j,n),label=tags20[k],steps=n*20,guards=0,arrays=len(keys),different=sum(nb),changed=' '.join(y for y,q in zip(keys,nb)if q),maxabs=max(float(abs(x-data[y]).max())for x,y in zip(buf,keys)))
if __name__=='__main__':
    # Start with the timing cases and one pair of splits. Keep all outputs in RAM.
    cases=[(j,n,k)for k in [0,3,1,2]for n in grids for j in [3,2,1,0]]
    cases=[(j,n,0)for n in grids for j in [2,3]]+[a for a in cases if a[2]!=0 or a[0]<2]
    with cf.ThreadPoolExecutor(max_workers=4) as pool,open('native20.csv','w')as h:
        for m,x in enumerate(pool.map(run,cases)):
            if not m:w=csv.DictWriter(h,x.keys());w.writeheader()
            w.writerow(x);h.flush();print(time.strftime('%FT%T'),m,x['label'],x['different'],flush=True)
