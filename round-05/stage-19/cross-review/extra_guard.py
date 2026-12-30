"""Post-hoc guard replay. New transient C file only. Test original sample bytes."""
from replay import *
import subprocess
src=(N/'src/rk8_var_s19.c').read_text()
hook='if (!(u < (double)S8_U_MAX) || !isfinite(u)) return GUARD_U_MAX;'
assert src.count(hook)==1
p=L/'more_checks.c'
p.write_text(src.replace(hook,hook+"""
    double xx=bg[4]-bg[0], yy=bg[5]-bg[1];
    if (!(h>0 && u<=.44*.44 && .25*(xx*xx+yy*yy)*inv_a*inv_a<=.21*.21)) return 8;
"""))
subprocess.run(['gcc','-std=c11','-O3','-march=native','-fno-math-errno','-ffp-contract=off','-fno-fast-math','-I'+str(V/'neon/src'),'-shared','-fPIC',str(p),'-lm','-o',str(L/'guard.so')],check=True)
import replay
replay.L=L
run2=Path('replay.py').read_text().split("if __name__")[0].replace("L/'n19.so'","L/'guard.so'")
exec(run2)
with cf.ThreadPoolExecutor(max_workers=4) as pool, open('extra_guard.csv','w')as sink:
 for k,r in enumerate(pool.map(run,new)):
  if not k:w=csv.DictWriter(sink,r.keys()); w.writeheader()
  w.writerow(r); sink.flush()
