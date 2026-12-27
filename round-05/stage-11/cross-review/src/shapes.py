"""Stage 11 shape experiment with a source-level change confined to the coefficient profile."""
from score import *
import integrate
from functools import partial
EPS={'minus':-.3,'cos':0.,'plus':.3}
ARMS={'q':('quarter',.25),'h':('ramp50',.5)}
def profile(u,e):
    x=.5*(1-np.cos(np.pi*u))
    y=2*x-1
    return x+e*x*(1-x)*y**3
def slope(u,e):
    z=np.cos(np.pi*u)**2
    return np.pi*.5*np.sin(np.pi*u)*(1+.5*e*z*(3-5*z))
def engines():
    source=Path('src/flow.c').read_text()
    old='return .5*(1.-cos(3.141592653589793*((i-left+c)/span)));'
    assert source.count(old)==1
    for shape in ['minus','plus']:
        body='double x=.5*(1.-cos(3.141592653589793*((i-left+c)/span))),y=2.*x-1.;\n    return x+('+str(EPS[shape])+')*x*(1.-x)*y*y*y;'
        path_src=Path('src')/(shape+'.c')
        expected=source.replace(old,body)
        if path_src.exists():assert path_src.read_text()==expected
        else:path_src.write_text(expected)
        build(shape)
def library(shape):
    original=libopen()
    if shape=='cos':return original
    lib=loadlib(shape)
    for method in ('run','obs','factor'):
        f=getattr(lib,method);g=getattr(original,method)
        f.argtypes=g.argtypes;f.restype=g.restype
    return lib
def check_shapes():
    rows=[]
    for shape,e in EPS.items():
        lib=library(shape)
        for n in (48000,96000):
            for code,(arm,w) in ARMS.items():
                l,span=ticks(arm,n)
                xx=np.arange(n+1)/n
                u=np.clip((xx-.5)/w+.5,0,1)
                f=np.array([lib.factor(i,0.,l,span) for i in range(n+1)])
                der=slope(u,e)/w
                delta=abs(f-profile(u,e)).max()
                area=np.trapezoid(f,dx=H/n)
                assert delta<1e-14 and abs(area-H*.5)<1e-12
                assert f[0]==0 and f[-1]==1 and abs(f[n//2]-.5)<1e-14
                assert np.all(np.diff(f)>=-1e-14) and abs(f+f[::-1]-1).max()<1e-14
                assert abs(der.max()-np.pi/(2*w))<1e-14
                assert abs(lib.factor(l-1,1.,l,span))==0 and lib.factor(l+span,0.,l,span)==1
                rows.append(dict(n=n,shape=shape,code=code,span=span,left=l,integral_yr=area,
                    max_rate_per_yr=der.max()/H,error=delta,peak_deviation=abs(f-profile(u,0.)).max()))
    pd.DataFrame(rows).to_csv('part2/profiles.csv',index=False)
def file_for(shape,start,n,arm):
    assert start==1300
    if arm=='base' or shape=='cos':return Path('part1')/f'{arm}_{n}.npz'
    return Path('part2')/f'{shape}_{arm}_{n}.npz'
def run_one(job):
    shape,start,n,arm,limit=job
    integrate.libopen=partial(library,shape)
    integrate.path=partial(file_for,shape)
    follow((start,n,arm,limit))
def main():
    settings['quarter']=(.5,.25)
    engines();check_shapes()
    if 'run' not in sys.argv:return
    jobs=[(shape,1300,n,name) for n in (96000,48000) for shape in ('minus','plus') for name,w in ARMS.values()]
    assert all(not file_for(*args).exists() for args in jobs)
    limit=time.monotonic()+365
    with get_context('fork').Pool(4) as pool:pool.map(run_one,[(*args,limit) for args in jobs],chunksize=1)
if __name__=='__main__':main()
