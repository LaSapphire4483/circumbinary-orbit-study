"""Post-seal checks on both compiled fields, ephemerides and an independent analytic Kepler reference."""
from engine import *
L2=ct.CDLL(str(work/'n19.so'))
L2.probe_ep_double_s19.argtypes=[ptr,i,d,i,ptr];L2.probe_ep_double_s19.restype=None
L2.probe_rhs_jac_s19.argtypes=[ptr,ptr,d,d,ptr,ptr,ptr];L2.probe_rhs_jac_s19.restype=None
L2.run_kepler_var_rk8_s19.argtypes=[ptr,ptr,i,i,ptr,ptr]
dist=np.linalg.norm
J=np.kron([[0.,1.],[-1.,0.]],np.eye(2))
def field(j,x,bg,rem,team):
    if team=='C':
        p=initial(j);p[0]=x;out=np.empty_like(p)
        assert not L.sample(address(p),address(bg),1 if rem==0 else 2,rem,address(out))
        return out[0]/units,(out[1:5]/units).T
    out=np.empty(4);M=np.empty((4,4))
    L2.probe_rhs_jac_s19(address(bg),address(x),-rem,-1.,address(units),address(out),address(M))
    return out/units,M
def main():
    for f in ['anchors.bin','finer.bin']:
        assert (ep[0]/f).read_bytes()[-192:]==(ep[1]/f).read_bytes()[:192]
    for folder,count in zip(ep,[336,528]):
        last=None
        for k,(s,n,step,fr,*truth)in enumerate(list(csv.reader((folder/'probes.csv').open()))[1:]):
            if s!=last:g=grid(int(s));last=s
            for lib in [L.probe,L2.probe_ep_double_s19]:
                out=np.empty(12);lib(address(g),int(step),float(fr),int(n),address(out))
                assert same(out,np.array(list(map(float.fromhex,truth))))
        assert k+1==count;print('Both probe readers exact',count)
    results=[]
    for j in range(4):
        old=np.load(U/'codex/data/base_128000.npz')['edges'][:,j]
        for k,rem in product([0,5,9,10,11,15,20],[0.,.5,1.]):
            x=old[k];bg=anchors[k];y0,M0=field(j,x,bg,rem,'C')
            for who in 'CN':
                y,M=field(j,x,bg,rem,who)
                r=dict(team=who,center=j,time=1720+k,removed=rem,field_rel=dist(y-y0)/dist(y0),jac_rel=dist(M-M0)/dist(M0),hamilton=dist(J@M+M.T@J)/dist(M))
                for h in [1e-4,1e-5,1e-6,1e-7]:
                    est=np.empty((4,4))
                    for l in range(4):
                        def f(delta):
                            u=x.copy(); u[l]+=delta*units[l]
                            return field(j,u,bg,rem,who)[0]
                        est[:,l]=(-f(2*h)+8*f(h)-8*f(-h)+f(-2*h))/(12*h)
                    r[str(h)]=dist(est-M)/dist(M)
                results.append(r)
    df=save('field',results);print(df.query('time==1720').groupby('team').max(numeric_only=True).T)
    print(df[['field_rel','jac_rel','hamilton']].max())
    out=[]
    for j,n in product(range(4),[4096,96000]):
        y=np.empty((21,4));M=np.empty((21,4,4));p=base[j]-cm
        assert not L2.run_kepler_var_rk8_s19(address(p),address(units),20,n,address(y),address(M))
        ref=control(j,np.arange(21,dtype=float));target_M=(ref[:,1:5]/units).transpose(0,2,1)
        re=dist(M-target_M,axis=(1,2))/dist(target_M,axis=(1,2))
        out.append(dict(center=j,n=n,state_err=norm((y-ref[:,0])/units).max(),matrix_rel=re.max(),at=1720+np.argmax(re)))
    print(save('kepler_check',out))
if __name__=='__main__':main()
