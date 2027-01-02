"""Post-review diagnostics, excluded from independent votes. Use unaltered s21 kernel for timing control and a separate guard recorder."""
from native import *
from raw import get,readraw
import concurrent.futures as cf
def run(case):
    j,n,arm=case
    i=f'j{j}_ref'if arm!='guard' else 'j1_w-'
    start,normal,tan,v=get(i)
    if arm=='guard':fn=record.run_var_rk8_s21;duration=20;lam=0;ref='r00'
    else:fn=k21.run_var_rk8_s21;duration=10;lam=float(arm=='early');ref=arm
    head=[str(cache[1]).encode(),p(start),p(v),p(units),1720,duration,n,0,D(lam),256]
    data=readraw('N',i,n,ref)
    out=[np.empty((s,dim))for s in [duration+1,duration*256]for dim in [4,16,4]]
    g=[ct.c_int32(),ct.c_int64(),ct.c_int32(),ct.c_int64()]
    rc=fn(*head,*map(p,out),*map(ct.byref,g))
    c,hits,reason,steps=[x.value for x in g];assert not rc
    err=0
    for idx,a in enumerate(data):
        e=a.reshape(len(a),-1)[:1+c*256]
        err+=np.count_nonzero(e[::256].view('u8')!=out[idx][:1+c].view('u8'))
        err+=np.count_nonzero(e[1:].view('u8')!=out[idx+3][:c*256].view('u8'))
    row=dict(id=i,n=n,control=arm,segments=c,hits=hits,reason=reason,attempted=steps,bits_different=err)
    if arm=='guard':
        q=np.array((ct.c_double*19).in_dll(record,'recorded'))
        d=q[3:7]-q[7:15].reshape(2,4).mean(0);r=norm(d[:2]);inv=2/r-norm(d[2:])**2/mu
        ecc=np.hypot(1-r*inv,np.sum(d[:2]*d[2:])*np.sqrt(inv/mu))
        row.update(local_i=q[0],stage=int(q[1])+1,c=q[2],time=1720+c+(q[0]+q[2])/n,e=ecc)
        assert hits==1 and reason==8 and c*n+q[0]+1==steps and ecc>.44
    print(row,flush=True);return row
s=(N/'src/rk8_s21.c').read_text()
m='if (*guard_reason != 0) return;'
assert s.count(m)==1
s='double recorded[19];\n'+s.replace(m,'''if (*guard_reason != 0) {
    recorded[0] = local_i; recorded[1] = s; recorded[2] = RK8_C[s];
    memcpy(recorded + 3,yt,4*sizeof(double)); memcpy(recorded + 7,bg,12*sizeof(double)); return;
}''')
(work/'capture.c').write_text(s)
subprocess.run(['gcc','-std=c11','-O3','-march=native','-fno-math-errno','-ffp-contract=off','-fno-fast-math','-shared','-fPIC','-I'+str(F/'stage-19/neon/src'),str(work/'capture.c'),'-lm','-o',str(work/'capture.so')],check=True)
record=ct.CDLL(str(work/'capture.so'))
rows=[run((1,n,'guard'))for n in [96000,128000]]
with cf.ThreadPoolExecutor(max_workers=4)as ex:rows.extend(ex.map(run,product([1,3],[96000,128000],['early','late'])))
save('posthoc_guard_control',rows)
