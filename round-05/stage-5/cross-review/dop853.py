"""DOP853 local verification of the negative-shadow results. Relative rather than inertial coordinates."""
import os,json,math
from pathlib import Path
from multiprocessing import get_context
import numpy as np,pandas as pd
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
here=Path(__file__).resolve().parent
os.chdir(here)
Z4=Path(os.environ.get('S4',here.parents[1]/'stage-4')).resolve()/'neon/data/timeseries'
c=json.loads((here.parent/'codex/inputs/v1_calibration.json').read_text())
A=c['a_p_res'];m=c['m_out'];mu=4*math.pi**2
def acc(x,y):
    r=x*x+y*y
    a=-mu/(r*math.sqrt(r))
    return a*x,a*y
def rhs(t,s):
    # r = star 2 - star 1, (x,y), (u,v) are the outer body and planet relative to the binary center.
    rx,ry,x,y,u,v,vr,wr,vx,vy,vu,vv=s.tolist()
    bx,by=acc(rx,ry)
    ax,ay=acc(x-.5*rx,y-.5*ry)
    cx,cy=acc(x+.5*rx,y+.5*ry)
    ox,oy=(ax+cx)/2,(ay+cy)/2
    gx,gy=acc(u-.5*rx,v-.5*ry)
    hx,hy=acc(u+.5*rx,v+.5*ry)
    jx,jy=acc(u-x,v-y)
    return [vr,wr,vx,vy,vu,vv,bx+m*(cx-ax),by+m*(cy-ay),
        (1+m)*ox,(1+m)*oy,.5*(gx+hx)+m*(jx+ox),.5*(gy+hy)+m*(jy+oy)]
def init(z,i):
    get=lambda tag:np.array([z[tag+'_'+k][i] for k in ['x','y','vx','vy']])
    a,b,o=get('s1'),get('s2'),get('out')
    q=np.array([z['p'+k+'_rel'][i] for k in ['x','y','vx','vy']])
    return np.array([b-a,o-(a+b)*.5,q]).reshape(3,2,2).transpose(1,0,2).ravel()
def profile(z,i):
    s=init(z,i)
    def kick(f):
        s[:2]*=f
        s[6:8]/=math.sqrt(f)
    kick(z['kick_scales_half'][i])
    span=z['t_yr'][i+1]-z['t_yr'][i]
    result=[];grid=np.arange(5001)*.004
    for a,b in [(0,span),(span,20.)]:
        sol=solve_ivp(rhs,(a,b),s,method='DOP853',dense_output=True,rtol=3e-12,atol=3e-14)
        assert sol.success
        result.append(sol.sol(grid[(grid<=b)&((grid>a) if a else (grid>=0))]))
        s=sol.y[:,-1].copy()
        if a==0:
            kick(z['kick_scales_rem'][i])
            err=np.linalg.norm((s-init(z,i+1))[4:6])
            kick(z['kick_scales_half'][i+1])
    x,y,u,v,vx,vy=np.hstack(result)[[2,3,4,5,8,9]]
    r=np.hypot(x,y);gm=mu*(1+m)
    a=1/(2/r-(vx*vx+vy*vy)/gm)
    es=(x*vx+y*vy)/np.sqrt(gm*a)
    ecc=np.arctan2(es,1-r/a)
    w=(x*vy-y*vx)/gm
    peri=np.arctan2(-w*vx-y/r,w*vy-x/r)
    phase=np.unwrap(np.arctan2(v,u)-(peri+ecc-es))
    k=2*np.pi
    angles=np.arange(np.ceil(phase[0]/k),np.floor(phase[-1]/k))[:,None]*k+np.arange(180)*k/180
    return CubicSpline(phase,np.hypot(u,v))(angles).mean(axis=0),err
def pair(row):
    tag,i=row
    def get(which):
        return profile(dict(np.load(Z4/f's4_p7_{tag}_{which}.npz')),i)
    a,x=get('ref');b,y=get('minus1e10')
    return dict(solver=tag,segment=i,dop_pct=np.sqrt(np.mean((a-b)**2))*100/A,residual_AU=max(x,y))
if __name__=='__main__':
    d=pd.read_csv('dense.csv').query('n==64000 and sign==-1')
    tasks=[(s,k) for s in ['ias15','whfast_dt'] for k in [1344,1355,1356,1357,1358,1359,1360,1361]
           if len(d[(d.solver==s)&(d.segment==k)])]
    with get_context('fork').Pool(4) as pool:
        res=pd.DataFrame(pool.map(pair,tasks))
    q=d.merge(res,on=['solver','segment'],validate='1:1')
    q['abs_diff_pp']=abs(q.dop_pct-q.G_pct)
    q.to_csv('dop853.csv',index=False)
    print(q[['solver','t','G_pct','dop_pct','abs_diff_pp','residual_AU']].to_string(index=False))
    assert ((q.dop_pct>=1)==(q.G_pct>=1)).all()
