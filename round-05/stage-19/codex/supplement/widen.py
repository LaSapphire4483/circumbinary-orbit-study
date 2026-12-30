"""Run only from the private Codex directory, with original binary64 tables and ephemeris."""
from engine import *
import re
out=Path('supplement')
def build():
    folder=U/'codex/src'
    m=(folder/'map.c').read_text()
    # Copy the same field expression. Keep the table lookup at binary64.
    m=m[m.index('typedef struct'):m.index('static inline double dist')]
    m=m[:m.index('static inline double invcube')]+m[m.index('#include "table.h"'):]
    m=m.replace('double','long double').replace('const long double (*tab)','const double (*tab)')
    s=(folder/'stage.c').read_text()
    s=s[s.index('static inline int safe'):s.index('int bytes12')]
    s=s.replace('double *peak','double *peak').replace('Real dt=(Real)ep_H.hi/n;', 'Real dt=(Real)ep_H.hi/n;')
    src='#include "ephem.h"\n#include <float.h>\n#define TRACKS 1\ntypedef long double Real;\n'+m+s
    src=re.sub(r'\b(sqrt|sin|cos|atan2)\(',r'\1l(',src)
    src+='\nint bits19(void){return LDBL_MANT_DIG;}\n'
    (work/'widen.c').write_text(src)
    subprocess.run(['sh',ep[0]/'compile.sh','-shared','-fPIC','-I',folder,'-I',ep[0],work/'widen.c','-o',work/'widen.so'],check=True)
def run(arg):
    ix,n,deadline=arg
    f=ct.CDLL(str(work/'widen.so'))
    assert f.bits19()>=64 and f.bits19()==np.finfo(np.longdouble).nmant+1
    f.segment15.argtypes=[ptr,i,i,i]+[ptr]*8
    x=starts[ix].astype(np.longdouble);d=np.zeros((11,256,4),dtype=np.longdouble)
    rec=[]
    for k in range(11):
        if time.monotonic()>deadline:raise RuntimeError('budget')
        peaks=np.zeros(1);bad=np.zeros(1,'i4');steps=np.zeros(1,'i4');g=grid(1720+k)
        code=f.segment15(address(g),n,2,256,*map(address,[A,B,C,x,d[k],peaks,bad,steps]))
        rec.append([k,code,steps[0],bad[0],peaks[0]])
        if code or steps[0]!=n or bad[0] or not np.array_equal(d[k,-1],x) or not np.isfinite(d[k]).all():
            np.savez(out/f'failed_{ix}_{n}.npz',stats=rec)
            raise ValueError((ix,n,k,rec[-1]))
    hi=d.astype(float);lo=(d-hi).astype(float);assert np.array_equal(hi.astype(np.longdouble)+lo,d)
    np.savez_compressed(out/f'wide_{ix}_{n}.npz',row=ix,n=n,hi=hi,lo=lo,start=starts[ix],stats=rec,precision=f.bits19())
    return ix,n
if __name__=='__main__':
    build()
    ids=[66,99]+list(pairs.query('center>=2 and direction=="direct"')[['minus','plus']].values.ravel()//32)
    assert len(set(ids))==10
    st=time.monotonic()
    print(time.strftime('%FT%T%z'),'20 supplemental paths',flush=True)
    with mp.get_context('fork').Pool(4)as pool:
        for result in pool.imap_unordered(run,[(j,n,st+900)for n,j in product([128000,96000],ids)]):
            print(result,round(time.monotonic()-st,2),flush=True)
    print(time.strftime('%FT%T%z'),'completed',flush=True)
