"""Post-seal limited native replays and field checks on fixed states."""
from base import *
from scipy.integrate._ivp import dop853_coefficients as dc
from multiprocessing import get_context
def testprobes():
    tests=[]
    for root,count in ((EP12,336),(EP15,528)):
        last=None
        for k,(seg,n,i,fr,*vs) in enumerate(list(csv.reader((root/'probes.csv').open()))[1:]):
            if seg!=last:g=grid(int(seg));last=seg
            y=np.array(list(map(float.fromhex,vs)));out=np.empty(12)
            for f in (ck.probe12,nk.probe_ep_double):
                f(addr(g),int(i),float(fr),int(n),addr(out));assert equal(y,out)
        assert k+1==count
        tests.append(dict(source=root.parent.name,rows=count,components=12*count,both_exact=True))
    write('probes',tests)
class State(ct.Structure):_fields_=[(s,dd)for s in 'xyuv']
ck.field.argtypes=[State,dd,dd,ii,ii,p];ck.field.restype=dd
nk.eval_harm_s15b_d.argtypes=[dd]*6+[ii,dd,p];nk.eval_harm_s15b_d.restype=dd
def grad(x,sep,beta,k,team):
    g=np.empty(4)
    if team=='N':
        u=nk.eval_harm_s15b_d(*x,sep,beta,k,-1.,addr(g));g=np.r_[g[2:],-g[:2]]
    else:u=ck.field(State(*x),sep**2,beta,k,20,addr(g))
    assert np.isfinite(g).all() and np.isfinite(u)
    return u,g
def gradients():
    out=[]
    for a,side,n in runs():
        x,y=get(a,side,n);s,l,m=spec[a]
        for i in (range(5) if l==4 else [0,1,49,120,199,200,300,377,399,400]):
            b=q[s+i-1300];r=x[i]-b[:2].mean(axis=0)
            d=b[1,:2]-b[0,:2];sep=np.linalg.norm(d);beta=np.arctan2(d[1],d[0])
            for k in (10,11):
                h,w=grad(r,sep,beta,k,'C');v,j=grad(r,sep,beta,k,'N')
                row=dict(origin=side,arm=a,n=n,edge=s+i,k=k,Hdiff=abs(h-v),rel=np.linalg.norm(w-j)/np.linalg.norm(w))
                for lab,vec in (('C',w),('N',j)):
                    def eval1(delta):return grad(r+delta,sep,beta,k,lab)[0]
                    vals=[]
                    for step in (1e-5,2e-6,4e-7):
                        eps=np.diag([.3,.3,11.,11.])*step
                        g=np.array([(eval1(-2*e)-8*eval1(-e)+8*eval1(e)-eval1(2*e))/(12*max(e)) for e in eps])
                        vals.append(np.linalg.norm(vec-np.r_[g[2:],-g[:2]])/np.linalg.norm(vec))
                    row[lab+'_FD']=min(vals)
                out.append(row)
    f=write('gradients',out);print('gradient maxima',f[['Hdiff','rel','C_FD','N_FD']].max().to_dict(),flush=True)
nk.run_cont_rk8_s15b.argtypes=[ct.c_char_p,p,ii,ii,ii,dd,dd,ii]+[p]*9;nk.run_cont_rk8_s15b.restype=ii
ck.segment15.argtypes=[p,ii,ii,ii]+[p]*8;ck.segment15.restype=ii
coef=[np.ascontiguousarray(k)for k in [dc.A[:12,:12],dc.B,dc.C[:12]]]
def run(side,a,n,s,l,m,x):
    before=np.ascontiguousarray(x).copy();edge=np.empty((l+1,4));edge[0]=before
    dense=np.empty((l,m,4))
    if side=='N':
        arrays=[np.zeros(length,dtype)for length,dtype in [(l,'i8'),(l,'i4'),(l,'i8'),(1,'i4'),(1,'i8'),(1,'i4'),(1,'i8')]]
        code=nk.run_cont_rk8_s15b(os.fsencode(CACHE12 if s<1500 else CACHE15),addr(before),s,l,n,-int(a in 'XD'),-int(a in 'YD'),m,*map(addr,[edge,dense]+arrays))
        assert not code and [int(x[0]) for x in arrays[3:]]==[l,0,0,n*l]
        assert not arrays[0].any() and not arrays[1].any() and np.all(arrays[2]==n)
    else:
        for i in range(l):
            g=grid(s+i);bad=np.zeros(1,'i4');steps=bad.copy();peak=np.zeros(1)
            code=ck.segment15(addr(g),n,'FXYD'.index(a),m,*map(addr,coef+[before,dense[i],peak,bad,steps]))
            assert code==0 and not bad[0] and steps[0]==n;edge[i+1]=before
    return edge,dense
def job(item):
    a,side,n=item
    e,y=get(a,side,n);o,d=get(a,side,n,True)
    s,l,m=spec[a];out=[]
    tests=[(s,l,m,e,y)] if a in 'FX' else [(1499,1,64,o[-2:],d[-1:])]+[(s+j,1,m,e[j:j+2],y[j:j+1])for j in (0,199,200,399)]
    for b,length,rate,edge,dense in tests:
        z,w=run(side,a,n,b,length,rate,edge[0])
        out.append(dict(arm=a,team=side,n=n,start=b,legs=length,rate=rate,edge_bits=equal(z,edge),sample_bits=equal(w,dense),max_edge=np.max(abs(z-edge)),max_dense=np.max(abs(w-dense))))
    return out
if __name__=='__main__':
    testprobes();gradients()
    with get_context('fork').Pool(3)as pool:rows=pool.map(job,list(runs()))
    kk=write('replay',[r for z in rows for r in z])
    print(kk.groupby('team').agg({'edge_bits':['sum','size'],'sample_bits':'sum','max_edge':'max','max_dense':'max'}))
