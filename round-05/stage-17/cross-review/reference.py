"""Post-seal independent reference in eccentric-anomaly coordinates and rescoring the Codex-only supplemental runs."""
from common import *
import mpmath as mp
mp.mp.dps=60
mu0=4*mp.pi**2
t=mp.mpf(H)*20
center=[sum(mp.mpf(float(x)) for x in q[420,:2,k])/2 for k in range(4)]
def orbit(u):
    x,y,v,w=[mp.mpf(float(a))-b for a,b in zip(u,center)]
    h=x*w-y*v;r=mp.sqrt(x*x+y*y);a=1/(2/r-(v*v+w*w)/mu0)
    ex=w*h/mu0-x/r;ey=-v*h/mu0-y/r;e=mp.sqrt(ex*ex+ey*ey)
    assert h>0 and 0<e<1
    E=mp.atan2((x*v+y*w)/mp.sqrt(mu0*a),1-r/a);n=mp.sqrt(mu0/a**3)
    mean=E-e*mp.sin(E)+n*t
    E=mp.findroot(lambda z:z-e*mp.sin(z)-mean,mean)
    cc,ss=mp.cos(E),mp.sin(E);l=mp.sqrt(1-e**2)
    X=a*(cc-e);Y=a*l*ss;f=a*n/(1-e*cc);V=-f*ss;W=f*l*cc
    return [(ex*X-ey*Y)/e,(ey*X+ex*Y)/e,(ex*V-ey*W)/e,(ey*V+ex*W)/e]
base=np.fromfile(SH/'starts.bin','<f8').reshape(-1,4)[:4]
pert=np.fromfile(SH/'perturbed.bin','<f8').reshape(-1,4)
meta=read(SH/'perturbed.csv')
end=[orbit(row)for row in pert]
cout=read(C17/'gains.csv').query('model=="Kepler" and t==1740')
nout=read(N17/'data/b2_kepler_control_1740.csv')
def key(s,h,epsilon):return dict(seed=s,source=h,eps=epsilon)
rows=[];diag=[]
for j,b in enumerate(base):
    seed=seeds[j//2];src='CN'[j%2]
    delta=(base[2*(j//2)]-base[2*(j//2)+1])/scale;v=delta/norm(delta)
    for ep in epses:
        M=[]
        subset=meta[(meta.base==seed+'_1720_'+src)&(meta.epsilon==ep)]
        for k,lab in enumerate(['x','y','px','py']):
            i0,i1=list(subset[subset.axis==lab].sort_values('sign').index)
            M.append(np.array([float(a-b)for a,b in zip(end[i1],end[i0])])/scale/((pert[i1,k]-pert[i0,k])/scale[k]))
        M=np.array(M).T
        s=norm(M.reshape(-1))/2;g=norm(M@v);sig=np.linalg.norm(M,ord=2)
        c=cout.query('seed==@seed and source==@src and eps==@ep').iloc[0]
        o=nout.query('seed==@seed and source==@src and epsilon==@ep').iloc[0]
        rows.append(dict(**key(seed,src,ep),S=s,G=g,A=g/s,sigma=sig,det=np.linalg.det(M),
                         rel_C_S=abs(c.S/s-1),rel_N_S=abs(o.S_kepler_1740/s-1),rel_C_G=abs(c.G/g-1),rel_N_G=abs(o.G_kepler_1740/g-1)))
    for n in grids:
        with load(C17/f'diag/base{j}_{n}.npz')as z:
            x=z['edges'];d=z['dense'];st=z['stats']
            assert x.shape==(21,4,4) and d.shape==(20,256,4,4) and equal(x[1:],d[:,-1]) and not z['timeout'] and np.isfinite(d).all()
            assert (st[:,:,0]==n).all() and not st[:,:,1].any() and st[:,:,2].max()<=.44
        c,a=[raw('C',r)[0][:21] for (s,o,h,ng),r in mainrows() if s==seed and o==1720 and ng==n]
        start=[c,a][j%2];assert equal(start[0],b)
        true=(c-a)/scale
        assert equal(true[0],delta)
        for k,ep in enumerate(epses):
            p,m=x[:,k*2+1],x[:,k*2]
            z=(p-m)/scale;dz=norm(z[0]);sig=norm(z)
            assert norm(z[0]/dz-v)<1.e-7 and abs(dz/(2*ep)-1)<1.e-7
            e=norm(z/dz*norm(delta)-true)/norm(true)
            mid=norm(((p-start)+(m-start))/scale)/sig
            for i in range(21):diag.append(dict(**key(seed,src,ep),n=n,t=1720+i,gain=sig[i]/dz,rel=e[i],mid=mid[i],signal=sig[i]))
k=write('kepler',rows)
print(k.round(7).to_string(index=False));print(k.filter(regex='rel_').max())
a=pd.DataFrame(diag)
gg=a.groupby(['seed','source','t'])
a['spread']=gg.gain.transform('max')/gg.gain.transform('min')
a['pass_all']=(a.spread<=1.1)&(gg.mid.transform('max')<=.1)&(gg.signal.transform('min')>1.e-12)&(a.rel<=.2)
a=write('single_side',a)
p=a.merge(read(C17/'diag/direct.csv'),on=['seed','source','eps','n','t'],suffixes=['','_archive'],validate='1:1')
assert len(p)==336 and (p.pass_all==p.closure).all()
for fld in ['gain','rel','mid','spread']:assert max(abs(p[fld]-p[fld+'_archive']))<1e-12
print(a.query('t==1740').groupby('seed').agg({'gain':['min','max'],'rel':'max','pass_all':'sum'}))
