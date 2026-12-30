"""Post-seal probe and field test. Use archived states solely as local arguments."""
from common import *
lib=ct.CDLL(str(W/'kernel.so'))
probe=lib.probe_ep_double_s20
probe.restype=None;probe.argtypes=[ptr,i,d,i,ptr]
rhs=lib.probe_rhs_jac_s20
rhs.restype=None;rhs.argtypes=[ptr,ptr,d,d,ptr,ptr,ptr,ptr]
def run():
    for folder,count in zip(ep,[336,528]):
        last=None
        for k,(s,n,step,fr,*truth)in enumerate(list(csv.reader((folder/'probes.csv').open()))[1:]):
            if s!=last:g=grid(int(s));last=s
            out=np.empty(12);probe(address(g),int(step),float(fr),int(n),address(out))
            assert same(out,np.array(list(map(float.fromhex,truth))))
        assert k+1==count;print(count,'exact',flush=True)
    rows=[]
    for j in range(4):
        with np.load(N19(j,128000))as z:x0=z['y_edges']
        for edge in [0,5,9,10,11,15,20]:
            x=x0[edge]
            bg=anchors[edge]
            p=initial(j);p[0]=x
            def at(xx,h):
                f=np.zeros(4);u=np.zeros((4,4));v=u.copy()
                rhs(address(bg),address(xx),-h,-1.,address(units),address(f),address(u),address(v))
                return f,u,v
            baseJ=at(x,0.)[1]
            for h in (0.,.25,.5,1.):
                out=np.zeros_like(p)
                assert L.sample(address(p),address(bg),2,h,address(out))==0
                f,u,v=at(x,h);jac=(out[1:5]/units).T
                errs=[]
                for w in [3e-5,3e-6,3e-7]:
                    cols=[]
                    for step in w*np.diag(units):
                        cols.append(sum(t*at(x+a*step,h)[0]for t,a in [(1,-2),(-8,-1),(8,1),(-1,2)])/(12*w*units))
                    errs.append(rel(np.stack(cols,axis=1),u))
                rows.append(dict(**meta(j),epoch=1720+edge,weight=h,relF=rel(f,out[0]),relJ=rel(u,jac),J10_abs=size(u-baseJ-v),J10rel=rel(v,u-baseJ) if h else 0,bestFD=min(errs)))
    x=save('posthoc_field',rows)
    print(x.max(numeric_only=True));assert x.relF.max()<1e-11 and x.relJ.max()<1e-11 and x.bestFD.max()<1e-6
if __name__=='__main__':run()
