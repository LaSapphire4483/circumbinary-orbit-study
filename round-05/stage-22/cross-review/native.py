"""Post-seal spot replays of original, unmodified Neon kernels. Only hashes persist."""
from engine import *
import concurrent.futures as cf
N21,E,P=[Path(os.environ[k]) for k in ('N21','E','P')]
s21=P/'round-05/stage-21/shared'
k21=ct.CDLL(str(work/'s21.so'));k22=ct.CDLL(str(work/'s22.so'))
def p(x):return ptr(address(x))
def job(args):
    j,tag,n,arm=args
    src=s21 if j==21 else E
    i=list(read(src/'starts.csv').id).index(tag)
    block=np.fromfile(src/'starts.bin','<f8').reshape(-1,4 if j==21 else 8,4)[i]
    f=f'{tag}_{n}_{arm}'
    head=[str(cache[1]).encode(),p(block[0]),p(block[3] if j==21 else block[4:]),p(units),1720,20,n]
    shapes=[(4,),(4,4),(4,) if j==21 else (4,4)]
    fields=[s+'_'+k for k in ['edges','dense']for s in ['y','M','xi' if j==21 else 'D']]
    out=[np.zeros(prefix+tail)for prefix in [(21,),(20,256)]for tail in shapes]
    g=[ct.c_int32(),ct.c_int64(),ct.c_int32()]
    if j==21:
        fn=k21.run_var_rk8_s21;head.extend([0,ct.c_double(int(arm[1:])/32),256])
    else:
        fn=k22.run_var4_rk8_s22;head.extend([int(arm=='r32'),256]);out.append(np.zeros((20,5)));fields.append('seg_audit')
        g.extend([ct.c_int32(),ct.c_int32(),ct.c_int32()])
    g.append(ct.c_int64())
    rc=fn(*head,*map(p,out),*map(ct.byref,g))
    assert rc==0 and [a.value for a in g[:3]]==[20,0,0] and g[-1].value==20*n
    if j==21:
        with np.load(N21/f'data/runs/{f}.npz')as archive:
            for k,a in zip(fields,out):assert same(a,archive[k]),k
    return dict(stage=j,run=f,steps=g[-1].value,**{k:sha(a.tobytes()) for k,a in zip(fields,out)})
if __name__=='__main__':
    cases=[(21,'j3_mS-',n,arm)for n in (96000,128000) for arm in ('r00','r16','r32')]
    cases+=[(22,key,n,ar)for key in ['j3_m3','j1_p1','j1_p3'] for n in (96000,128000)for ar in ('r00','r32')]
    with cf.ThreadPoolExecutor(max_workers=4) as ex,open('native.csv','w') as f:
        w=csv.DictWriter(f,['stage','run','steps','y_edges','M_edges','xi_edges','D_edges','y_dense','M_dense','xi_dense','D_dense','seg_audit']);w.writeheader()
        for x in ex.map(job,cases):
            print(x['run'],flush=True);w.writerow(x);f.flush()
