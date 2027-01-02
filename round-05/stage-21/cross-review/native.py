"""Post-seal selected kernel reruns. Run to the original stop or through the requested boundary."""
from engine import *
import concurrent.futures as cf
import math
env=os.environ; N,T,P,S=[Path(env[k]) for k in ('N','T','P','J')]
D=ct.c_double
k20=ct.CDLL(str(work/'kernel.so'));k21=ct.CDLL(str(work/'s21.so'))
def p(x):return ptr(address(x))
def compare(args):
    mode,tag,n,arm,end=args
    col=int(tag[1])
    data=np.fromfile(S/'starts.bin',dtype='<f8').reshape(-1,4,4)
    j=list(read(S/'starts.csv').id).index(tag);start,normal,tan,v=data[j];alpha=float.fromhex(read(S/'starts.csv').alpha_hex.iloc[j])
    head=[str(cache[1]).encode(),p(start)]
    if mode=='A':
        f=T/f"neon/data/twopath/twopath_{seed(col)}_{meta(col)['source']}_{n}.npz"
        fn=k20.run_twopath_rk8_s20
        head.extend([p(v),p(tan),p(normal),D(math.sqrt(1-alpha**2)),D(alpha),p(units),1720,20,n,D(0.),D(1.),256])
        fields=['edges_80','dense_48']
    else:
        f=N/f'data/runs/{tag}_{n}_{arm}.npz'
        fn=k21.run_var_rk8_s21
        m={'early':1,'late':2}.get(arm,0)
        lam=1. if m else int(arm[1:])/32
        head.extend([p(v),p(units),1720,end,n,m,D(lam),256])
        fields=[x+'_'+y for y in ('edges','dense') for x in ('y','M','xi')]
    with np.load(f) as a:
        r=[a[k] for k in fields]
        cred=(int(a['completed_segs']),int(a['guard_reason']),int(a['total_steps']))
    out=[np.zeros_like(x,order='C')for x in r]
    g=[ct.c_int32(),ct.c_int64(),ct.c_int32(),ct.c_int64()]
    rc=fn(*head,*map(p,out),*map(ct.byref,g))
    complete,hits,reason,steps=[x.value for x in g];assert not rc
    target=min(end,cred[0]);prefix=min(complete,target)
    errs={};count=0
    for a,b,key in zip(out,r,fields):
        lim=prefix+int("edges"in key);a=a[:lim];b=b[:lim]
        count+=int(np.sum(a.view('u8')!=b.view('u8')))
        errs[key]=abs(a-b).max()
    return dict(mode=mode,id=tag,n=n,arm=arm,requested=end,complete=complete,reason=reason,steps=steps,archived_complete=cred[0],archived_reason=cred[1],archived_steps=cred[2],compared=prefix,changed=count,maxabs=max(errs.values()),hash=sha(f.read_bytes()))
if __name__=='__main__':
    cases=[('A',f'j{j}_ref',n,'twopath',20) for n in [96000,128000] for j in [0,3]]
    cases+=[('B','j1_w-',n,'r00',20) for n in [96000,128000]]
    cases+=[('B',f'j{j}_ref',n,'r16',20) for n in [96000,128000] for j in [1,3]]
    cases+=[('B',f'j{j}_ref',n,a,10)for j in (1,3)for n in (96000,128000)for a in ('early','late')]
    with cf.ThreadPoolExecutor(max_workers=4)as ex,open('posthoc_native.csv','w')as f:
        for i,x in enumerate(ex.map(compare,cases)):
            if not i:w=csv.DictWriter(f,x.keys());w.writeheader()
            print(time.strftime('%FT%T'),x['id'],x['n'],x['arm'],x['changed'],x['reason'],x['steps'],flush=True);w.writerow(x);f.flush()
