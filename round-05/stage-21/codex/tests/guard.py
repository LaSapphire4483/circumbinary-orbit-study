"""Diagnostic replay only. Start at the last accepted boundary and report the rejected RK state."""
from run import *
import subprocess
path=work/'phase.cpp'
s=path.read_text()
before='if(flow(p,bg,mode,rem,k[j],audit))return 1+j;'
assert s.count(before)==1
s=s.replace(before,'''if(flow(p,bg,mode,rem,k[j],audit)){
                memcpy(audit+5,p,4*sizeof(double));
                memcpy(audit+9,bg,12*sizeof(double));
                return 1+j;
            }''')
(work/'locate.cpp').write_text(s)
subprocess.run(['g++','-std=c++17','-O3','-march=native','-fno-math-errno','-ffp-contract=off','-fno-fast-math','-Wall','-Wextra','-fPIC','-shared','-I'+str(F/'stage-12/shared'),'-I'+str(F/'stage-18/codex/src'),str(work/'locate.cpp'),'-o',str(work/'locate.so')],check=True)
diag=ct.CDLL(str(work/'locate.so'))
diag.stage21.argtypes=lib.stage21.argtypes
records=[]
for r in read('runs.csv').itertuples():
    if not r.rc:continue
    idx=r.stopped-1720
    with np.load('raw/'+r.run+'.npz') as z:
        start=z['samples'][-1,-1].copy()if idx else z['start'];old=z['audit'][-1]
    a=np.zeros(21);vals=np.zeros((256,6,4));g=grid(r.stopped)
    rc=diag.stage21(address(g),r.n,arms[r.arm],idx,256,*map(address,[A,B,C,start,vals,a]))
    assert r.rc==rc and same(a[:5],old)and 1<=rc<=12
    y=a[5:9];bg=a[9:].reshape(3,4)
    x,v=(y-bg[:2].mean(0)).reshape(2,2)
    sma=1/(2/norm(x)-v@v/mu)
    ecc=np.sqrt((1-norm(x)/sma)**2+(x@v)**2/(mu*sma))
    ratio=norm(bg[0,:2]-bg[1,:2])/(2*sma)
    mom=x[0]*v[1]-x[1]*v[0]
    why=[code for condition,code in [(not np.isfinite(y).all(),'finite'),(not 0<sma<5,'a'),(mom<=0,'angular'),(ecc>.44,'eccentricity'),(ratio>.21,'ratio')]if condition]
    assert why
    records.append(dict(run=r.run,previous=r.stopped,completed=int(a[4]),rk_stage_1based=rc,abscissa=C[rc-1],time=r.stopped+(a[4]+C[rc-1])/r.n,
        a=sma,e=ecc,h=ratio,mom=mom,reason='+'.join(why),same_audit=True,last_right_endpoint=r.stopped+int(a[4]//(r.n//256))/256,
        state=' '.join(t.hex()for t in y),background=' '.join(t.hex() for t in bg.ravel())))
if records:print(save('tests/guard',records)[['run','previous','completed','rk_stage_1based','time','e','reason','same_audit']].to_string(index=False))
