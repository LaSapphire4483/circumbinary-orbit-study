"""Localize original domain stops without changing the original outcome."""
import sys;sys.path.insert(0,'src')
from run import *
import subprocess
src=Path('src/modify.c').read_text()
def compile_probe():
    s=src.replace('))return NAN;', ')){fprintf(stderr,"e=%.14g alpha=%.14g a=%.14g angular=%.14g\\n",sqrt(z),sqrt(h),a,x*v-y*u);return NAN;}')
    Path('extra/probe.c').write_text('#include <stdio.h>\n'+s)
    subprocess.run(['gcc','-O3','-march=native','-fno-math-errno','-ffp-contract=off','-fPIC','-shared','-Isrc','extra/probe.c','-o','extra/probe.so','-lm'],check=True)
compile_probe()
probe=ct.CDLL(str(Path('extra/probe.so').resolve()));probe.segment.argtypes=lib.segment.argtypes
for file in sorted(Path('results').glob('*.npz')):
    z=np.load(file);rc=str(z['finish'])
    if rc=='ok':continue
    p=z['states'][-1].copy();kick(p)
    n=int(z['n']);i=1229+len(z['states'])
    print(file,rc,i,flush=True)
    r=probe.segment(p,H/n,n,i,int(z['stride']),np.empty((1600,len(p),4)),np.zeros(1))
    assert rc.endswith('_'+str(r))
