"""Compare switch states before the trajectories can separate."""
from audit import *
def replay(n):
    lib=libopen();y=np.empty((n+1,4,4))
    seed=archive(9)[1300]
    y[0]=seed;kick(y[0],H)
    assert lib.run(y,n,H/n,matrix,weights,nodes,0,-1,0)==0
    if n==64000:
        with np.load(C/'part2/base_64000.npz') as b:
            assert np.array_equal(y[::20],b['fine'])
    return y
def observe_step(p):
    center=(p[0]+p[1])*.5
    z,l,a=orb(p[3]-center)
    b=p[1]-p[0]
    zb,lb,ab=orb(b)
    beta=np.arctan2(b[1],b[0])
    wrap=lambda x:float(np.degrees(np.angle(np.exp(1j*x))))
    psi=lambda k:wrap(k*l-2*beta-(k-2)*np.angle(z))
    return dict(planet_a=float(a),e=float(abs(z)),phi=wrap(l),binary_a=float(ab),binary_long=wrap(beta),psi10=psi(10),psi11=psi(11))
def main():
    lib=libopen();now=[]
    table=pd.read_csv(N/'p2_probe_jumps.csv')
    for n in (64000,96000):
        y=replay(n)
        center=observe_step(y[n//2])
        for step in table.itertuples():
            m=step.m_seg
            i=int(round(n*m));assert i==n*m
            state=y[i];v=vcorr(lib,state,[1.])
            dv=np.linalg.norm(v[3,2:]-state[3,2:])
            x=observe_step(state);alt=observe_step(v)
            wrap=lambda x:(x+180.)%360.-180.
            now.append(dict(n=n,m=m,days=(m-.5)*H*365.25,**x,dv=dv,de=alt['e']-x['e'],
                delta_planet_long=wrap(x['phi']-center['phi']),delta_binary_long=wrap(x['binary_long']-center['binary_long']),
                delta_psi10=wrap(x['psi10']-center['psi10']),delta_psi11=wrap(x['psi11']-center['psi11']),
                delta_a_binary=x['binary_a']-center['binary_a'],
                error_dv=dv-step.dv_norm_au_yr,error_psi10=wrap(x['psi10']-step.psi10_pre_deg),
                error_psi11=wrap(x['psi11']-step.psi11_pre_deg),error_time=t_err(m,step)))
    g=pd.DataFrame(now)
    g.to_csv('probe_switch_check.csv',index=False)
    print(g[g.n==96000][['m','days','delta_psi10','delta_psi11','delta_planet_long','delta_binary_long','delta_a_binary','dv']].to_string(index=False))
    print(g.filter(regex='^error').abs().max())
def t_err(m,step):return step.t_switch_yr-H*(1300+m)
if __name__=='__main__':main()
