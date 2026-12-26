"""Short independent restarts for the post-exchange question in follow-up.md."""
from pathlib import Path
import ctypes as ct,os,subprocess,json,tempfile
from multiprocessing import get_context
import numpy as np,pandas as pd
from scipy.interpolate import CubicSpline
here=Path(__file__).resolve().parent
os.chdir(here)
Z4=Path(os.environ.get('S4',here.parents[1]/'stage-4')).resolve()/'neon/data/timeseries'
Z=here.parent/'neon/data/timeseries'
C=here.parent/'codex'
A=json.loads((C/'inputs/v1_calibration.json').read_text())['a_p_res']
mu=4*np.pi**2
def longitude(q): # outer osculating mean longitude
    x=q[:,0]+1j*q[:,1]; v=q[:,2]+1j*q[:,3]
    ev=(v.imag-1j*v.real)*(x.conj()*v).imag/(mu*1.03)-x/abs(x)
    a=x*ev.conj()/abs(x)
    E=np.angle(a.real+abs(ev)**2+1j*np.sqrt(1-abs(ev)**2)*a.imag)
    return E-abs(ev)*np.sin(E)+np.angle(ev)
def profile(block,z,i,n):
    p=np.empty((10,4))
    for j,label in enumerate(['s1','s2','out','p']):
        p[j]=[z['p'+s+'_inert' if j==3 else label+'_'+s][i] for s in ['x','y','vx','vy']]
    p[4:]=p[3]
    def scale(f):
        cent=(p[0]+p[1])/2
        p[:2]=cent+(p[:2]-cent)*[f,f,f**-.5,f**-.5]
    dur=z['t_yr'][i+1]-z['t_yr'][i]
    traj=[(p[2:4]-.5*(p[0]+p[1]))[None,:,:]]
    times=[np.array([0.])]
    for j,(dt,ns) in enumerate([(dur,4000),(20-dur,1200)]):
        scale(z['kick_scales_half'][i+j])
        steps=n if j==0 else (n//32000)*9600
        out=np.empty((ns,6,4))
        assert block(p,dt/steps,steps,ns,0,out)==0
        traj.append(out[:,2:4]-.5*(out[:,0:1]+out[:,1:2]))
        times.append((dur if j else 0)+dt*np.arange(1,ns+1)/ns)
        if not j:scale(z['kick_scales_rem'][i])
    q=CubicSpline(np.concatenate(times),np.vstack(traj))(np.arange(5001)*.004)
    lo=longitude(q[:,0])
    assert abs(np.angle(np.exp(1j*(lo[0]-z['lam_out'][i]))))<1e-7
    x=q[:,1,0]+1j*q[:,1,1]
    az=(np.unwrap(np.angle(x))-np.unwrap(np.angle(np.exp(1j*lo))))/(2*np.pi)
    assert np.all(np.diff(az)>0)
    grid=np.arange(np.ceil(az[0]),np.floor(az[-1]))[:,None]+np.arange(180)/180
    return CubicSpline(az,abs(x))(grid).mean(axis=0)
def run(job):
    tag,n,library=job
    block=ct.CDLL(library).block
    arr=np.ctypeslib.ndpointer(dtype='float64',flags='C_CONTIGUOUS')
    block.argtypes=[arr,ct.c_double,ct.c_int,ct.c_int,ct.c_int,arr]
    block.restype=ct.c_int
    z=[];cuts=[]
    for suffix in ['ref','plus1e10','minus1e10']:
        base=f'p7_{tag}_{suffix}'
        a=dict(np.load(Z4/f's4_{base}.npz'))
        b=dict(np.load(Z/f's5_unrenorm_{base}.npz'))
        for key in set(a)&set(b)-{'units_json'}:
            assert np.array_equal(a[key],b[key],equal_nan=True),key
        z.append(a)
        cuts.append(json.loads((Z/f's5_unrenorm_{base}_meta.json').read_text())['t_unlock_yr'])
    out=[]; t=z[0]['t_yr']
    for i in range(np.argmin(abs(t-17500)),len(t)-1):
        if t[i]+20>=min(cuts[0],max(cuts[1:])):break
        ref=profile(block,z[0],i,n)
        for j,sg in [(1,1),(2,-1)]:
            cut=min(cuts[0],cuts[j])
            if t[i]+20>=cut:continue
            other=profile(block,z[j],i,n)
            out.append(dict(solver=tag,n=n,sign=sg,segment=i,t=t[i],cut=cut,
                            G_pct=np.sqrt(np.mean((ref-other)**2))*100/A))
    return out
if __name__=='__main__':
    with tempfile.TemporaryDirectory() as tmp:
        so=str(Path(tmp)/'planar.so')
        subprocess.run(['cc','-O3','-march=native','-fno-math-errno','-ffp-contract=off','-fPIC','-shared',
                        str(C/'src/planar.c'),'-o',so,'-lm'],check=True)
        jobs=[(tag,n,so) for tag in ['whfast_dt','ias15'] for n in [32000,64000]]
        with get_context('fork').Pool(4) as pool:
            d=pd.DataFrame(sum(pool.map(run,jobs),[]))
    d.to_csv('dense.csv',index=False)
    print(d.groupby(['solver','n','sign']).G_pct.agg(['size','max']))
