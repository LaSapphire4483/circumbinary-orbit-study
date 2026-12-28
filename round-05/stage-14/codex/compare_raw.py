"""Compare independent replays to this seal, including all bit patterns."""
from pathlib import Path
import numpy as np,sys
left,right=map(Path,sys.argv[1:])
names={f'{a}_{n}.npz' for a in ('full','drop10','drop11','both') for n in (96000,128000)}
assert {p.name for p in left.glob('*.npz')}==names=={p.name for p in right.glob('*.npz')}
diff=0
for name in sorted(names):
    with np.load(left/name,allow_pickle=False) as f,np.load(right/name,allow_pickle=False) as g:
        assert set(f.files)==set(g.files)
        for col in f.files:
            a,b=f[col],g[col]
            if a.shape!=b.shape or a.dtype!=b.dtype:
                print(name,col,'type/shape',a.dtype,a.shape,b.dtype,b.shape);diff+=1;continue
            if a.tobytes()!=b.tobytes():
                i=next(i for i,(x,y) in enumerate(zip(a.tobytes(),b.tobytes())) if x!=y)
                print(name,col,'first mismatch at',np.unravel_index(i//a.itemsize,a.shape))
                diff+=1
print('arrays compared in',len(names),'archives, differences',diff)
if diff:sys.exit(1)
