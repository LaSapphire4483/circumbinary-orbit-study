"""Private post-exchange diagnostics, run with cwd=cross-review."""
import sys
sys.path.insert(0,'src')
from score import *
import integrate as solver
modes=dict(mass='t<3',tracer='t==3',both='1')
settings.update(left=(.5025625,0),right=(.502625,0),early=(.497,0),early2=(.498,0),w10=(.5,.10))
settings.update({k:(.5,.1) for k in modes})
def pathfn(start,n,name):return Path('extra')/f'{name}_{n}.npz'
def prepare():
    build('flow')
    original=Path('src/flow.c').read_text()
    for mode,cond in modes.items():
        eq=''.join(f'double d{x}=dt*tmp.{x}-err[t].{x}; s[t].{x}=q[t].{x}+d{x}; err[t].{x}=(s[t].{x}-q[t].{x})-d{x};\n' for x in 'xyuv')
        line='s[t]=axpy(q[t],dt,tmp);'
        decl='State k[12][4],s[4];'
        assert original.count(line)==original.count(decl)==1
        modified=original.replace(decl,decl+' State err[4]={0};').replace(line,'if(j==12 && ('+cond+')){\n'+eq+'}else '+line)
        Path('src/'+mode+'.c').write_text(modified)
        build(mode)
def run_one(job):
    solver.path=pathfn
    mode=job[2]
    def open_mode():
        so=loadlib(mode)
        original=libopen()
        for attr in ['run','obs','factor']:
            f,g=getattr(so,attr),getattr(original,attr)
            f.argtypes,f.restype=g.argtypes,g.restype
        return so
    solver.libopen=open_mode if mode in modes else libopen
    assert follow.__globals__['path'] is pathfn
    follow(job)
if __name__=='__main__':
    prepare()
    jobs=[(n,arm) for n in (96000,128000) for arm in ['left','right']]+[(n,arm) for n in (96000,128000) for arm in modes]+[(128000,x) for x in ('early','early2')]
    if sys.argv[1]=='run':
        limit=time.monotonic()+800
        assert not list(Path('extra').glob('*.npz'))
        for n,a in jobs:print(n,a,ticks(a,n),flush=True)
        with get_context('fork').Pool(4) as pool:
            pool.map(run_one,[(1300,n,a,limit) for n,a in jobs],chunksize=1)
    rows=[load(pathfn(1300,n,a),libopen())[0] for n,a in jobs]
    pd.DataFrame(rows).to_csv('extra/events.csv',index=False)
    print(pd.DataFrame(rows)[['arm','n','stop','raw','returns','final']].to_string(index=False))
