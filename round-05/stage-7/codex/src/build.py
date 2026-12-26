"""Build two widths of the same Stage 6 Hamiltonian map. Independent per-arm guards."""
from pathlib import Path
import subprocess as sp
flags=['gcc','-O3','-march=native','-fno-math-errno','-ffp-contract=off','-fPIC','-shared','-Isrc']
def compile(src,out):sp.run(flags+[src,'-o',out,'-lm'],check=True)
compile('extra/extended.c','extra/extended.so')
for w in (1,3):
    n=3+4*w
    header=Path('src/planar15.h').read_text().replace('#define N 15',f'#define N {n}')
    src=Path('extra/extended.c').read_text().replace('#include "planar15.h"',header)
    src=src.replace('State *p,double h,double *err','State *p,double h,double *err,int *bad')
    src=src.replace('State *out,double *err','State *out,double *err,int *bad')
    src=src.replace('weight*stride*dt,err','weight*stride*dt,err,bad')
    src=src.replace('for(int j=6;j<15;j++){',f'for(int j={3+w};j<N;j++){{\n       if(bad[j])continue;')
    src=src.replace('j>=12',f'j>={3+3*w}').replace('j<9?',f'j<{3+2*w}?')
    src=src.replace('return 100+j;','{bad[j]=1;break;}')
    src=src.replace('if(res>1e-13)return 200+j;','if(bad[j])continue; if(res>1e-13){bad[j]=2;continue;}')
    src=src.replace('No counterterm on bodies 0-5.','No counterterm on massive bodies or direct tracers.')
    file=f'src/map{w}.c'
    Path(file).write_text(src)
    compile(file,f'src/map{w}.so')
