"""Known-target reruns on the unchanged Stage 10 Codex solver."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path('src').resolve()))
from score import *
import integrate as solver
probes={'m494':(.494,0),'m497':(.497,0),'m503':(.503,0),'m506':(.506,0),'w02':(.50,.02),'w10':(.50,.10)}
settings.update(probes)
jobs=[(1300,n,a) for n in (96000,64000) for a in probes]+[(1300,96000,'step50'),(1300,160000,'ramp25'),(1300,128000,'w10'),(1300,160000,'w10')]
def target(start,n,name):
    return Path('supplements')/f'{name}_{n}.npz'
def run():
    build('flow')
    solver.path=target
    assert follow.__globals__["path"] is target
    lib=libopen()
    for s,n,a in jobs:
        assert not target(s,n,a).exists()
        l,span=ticks(a,n)
        assert lib.factor(l-1,1,l,span)==0. and lib.factor(l+span,0,l,span)==1.
        if span:assert abs(lib.factor(l+span//2,0,l,span)-.5)<1e-14
    until=time.monotonic()+600
    with get_context('fork').Pool(4) as pool:pool.map(follow,[(*job,until) for job in sorted(jobs,key=lambda z:-z[1])],chunksize=1)
def score_all():
    lib=libopen();rows=[]
    for job in jobs:
        r,g,_=load(target(*job),lib)
        rows.append(r)
    pd.DataFrame(rows).to_csv('supplements/events.csv',index=False)
    print('Recomputed',len(rows))
if __name__=='__main__':
    if 'run' in sys.argv:run()
    score_all()
