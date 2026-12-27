"""Repair first-run file routing. Invoke only after the first pool exits."""
from postcheck import *
import shutil
if __name__=='__main__':
    solver.path=target
    assert follow.__globals__['path'] is target
    missing=[]
    for s,n,a in jobs:
        f=target(s,n,a)
        orig=Path('part2')/f.name
        if orig.is_file():
            if f.is_file():assert f.read_bytes()==orig.read_bytes()
            else:shutil.copyfile(orig,f)
        if not f.is_file():missing.append((s,n,a))
    print('Missing outputs before technical retry',missing,flush=True)
    limit=time.monotonic()+600
    if missing:
        with get_context('fork').Pool(4) as pool:pool.map(follow,[(*j,limit) for j in sorted(missing,key=lambda z:-z[1])],chunksize=1)
    score_all()
