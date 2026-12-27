"""Recompute orbital clocks and kicks at all step nodes, using a continuous baseline."""
from clocks import *
def wrap(a):
    return (a+180.)%360.-180.
def main():
    if not Path('src/flow.so').exists():build('flow')
    lib=libopen()
    n=96000
    buf=np.empty((n+1,4,4))
    buf[0]=hist[1300];kick(buf[0],H)
    assert not lib.run(buf,n,H/n,matrix,weights,nodes,0,-1,0)
    assert np.array_equal(buf[::n//3200],np.load(C/'part1/base_96000.npz')['fine'])
    b=buf[:,1]-buf[:,0];p=buf[:,3]-.5*(buf[:,0]+buf[:,1])
    eb,lb,ab=orb(b);ep,lp,ap=orb(p)
    phi_b=np.unwrap(np.arctan2(b[:,1],b[:,0]))
    lp=np.unwrap(lp)
    phi_p=np.unwrap(np.arctan2(p[:,1],p[:,0]))
    psi10=np.degrees(10*lp-2*phi_b-8*np.angle(ep))
    psi11=np.degrees(11*lp-2*phi_b-9*np.angle(ep))
    idx=lambda t:round(n*t)
    df=pd.read_csv(N/'p2_switch_diagnostics.csv')
    jumps=[]
    for r in df[df.w_seg==0].itertuples():
        i=idx(r.m_seg)
        v=vcorr(lib,buf[i],[1.])
        dv=v[3,2:]-buf[i,3,2:]
        diff=abs(np.linalg.norm(dv)-r.dv_norm_au_yr)
        jumps.append(dict(m=r.m_seg,arm=r.arm,Pb_d=365.25*ab[i]**1.5,Pp_d=365.25*ap[i]**1.5,
            ab=ab[i],ap=ap[i],psi10=wrap(psi10[i]),psi11=wrap(psi11[i]),jump=np.linalg.norm(dv),jump_err=diff,
            psi10_err=abs(wrap(psi10[i]-r.psi10_pre_deg)),psi11_err=abs(wrap(psi11[i]-r.psi11_pre_deg)),
            binary_angle_err=abs(wrap(np.degrees(phi_b[i])-r.lam_b_pre_deg)),lambda_p_err=abs(wrap(np.degrees(lp[i])-r.lam_p_pre_deg))))
    v=pd.DataFrame(jumps)
    print(v.filter(regex='_err').max())
    print(v.head(2).to_string(index=False))
    v.to_csv('switch.csv',index=False)
    rows=[]
    for start,end in [(.5025625,.502625),(.499,.501),(.502,.504),(.4925,.5),(.5,.5075),(.503,.5105),(.5,.503),(.49,.51),(.493,.513)]:
        i,j=idx(start),idx(end)
        rows.append(dict(start=start,end=end,days=(j-i)*H*365.25/n,
          binary_turns=(phi_b[j]-phi_b[i])/(2*np.pi),planet_mean_turns=(lp[j]-lp[i])/(2*np.pi),
          planet_azimuth_turns=(phi_p[j]-phi_p[i])/(2*np.pi),Pb_d=365.25*ab[i]**1.5,Pp_d=365.25*ap[i]**1.5))
    times=pd.DataFrame(rows)
    print(times.to_string(index=False));times.to_csv('turns.csv',index=False)
    print('H',H,'bounds',114*H,125*H,'shapes',7*H,10*H,16*H,26*H)
if __name__=='__main__':main()
