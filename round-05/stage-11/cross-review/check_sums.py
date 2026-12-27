"""Verify the arithmetic variants against regular integration at the first edge and against the stored histories."""
from postcheck import *
from clocks import clocks
def read(p):
    q=np.load(p)
    return q['states']
def verify():
    reports=[]
    for n in [96000,128000]:
        l,span=ticks('w10',n)
        for a in ['w10','mass','tracer','both']:
            fn=Path('reference' if a=='w10' else 'extra')/f'{a}_{n}.npz'
            if not fn.is_file():continue
            with np.load(fn) as z:
                st=z['states'];obs=z['stats'];fine=z['fine']
            assert (st[0]==archive(9)[1300]).all()
            lib=libopen()
            fnlib=lib if a=='w10' else loadlib(a)
            fnlib.run.argtypes=lib.run.argtypes;fnlib.run.restype=lib.run.restype
            q=np.empty((n+1,4,4))
            q[0]=st[0];kick(q[0],H)
            assert fnlib.run(q,n,H/n,matrix,weights,nodes,0,l,span)==0
            assert np.array_equal(fine,q[::n//3200])
            final=q[-1].copy();kick(final,H)
            assert np.array_equal(final,st[1])
            r,d=clocks(st)
            reports.append(dict(n=n,addition=a,first_segment_exact=True,T=r['raw'],direction=r['direction'],
                theta1476=d[176],theta1477=d[177],theta1500=d[-1],peak=r['peak'],returns=r['returns'],
                max_dE=obs[:,1].max(),max_dL=obs[:,2].max(),max_e=obs[:,3].max(),max_jump_rad=obs[:,7:9].max()))
    v=pd.DataFrame(reports)
    print(v.to_string(index=False))
    assert len(v)==8 and (v.max_dE<1e-8).all() and (v.max_dL<1e-8).all() and (v.max_jump_rad<np.pi).all()
    v.to_csv('sums.csv',index=False)
if __name__=='__main__':verify()
def identities():
    rows=[]
    for n in [96000,128000]:
        for i,j in [('mass','both'),('w10','tracer')]:
            def loadmap(key):
                return np.load(Path('reference' if key=='w10' else 'extra')/f'{key}_{n}.npz')
            a=loadmap(i);b=loadmap(j)
            r,d=clocks(a['states']);s,e=clocks(b['states'])
            for k in ['states','fine','dense']:
                assert a[k][...,:3,:].tobytes()==b[k][...,:3,:].tobytes()
            def firstover(t):
                x=np.flatnonzero(abs(d-e)>t)
                return int(x[0])+1300 if x.size else -1
            rows.append(dict(N=n,mode1=i,mode2=j,same_massive_edges=True,same_massive_dense=True,same_massive_fine=True,
                dx_p_1301_AU=np.linalg.norm(a['states'][1,3,:2]-b['states'][1,3,:2]),dtheta1301=d[1]-e[1],
                over1=firstover(1),over10=firstover(10),over90=firstover(90),T1=r['raw'],T2=s['raw'],
                sign1=r['direction'],sign2=s['direction']))
    w=pd.DataFrame(rows);w.to_csv('identities.csv',index=False);print(w.to_string(index=False))
if __name__=='__main__':identities()
