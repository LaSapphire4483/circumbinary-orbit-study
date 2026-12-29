from common import *
import multiprocessing as mp
def job(w):
    team,r,j=w;x,y=raw(team,r);t=int(r['start'])+j
    a,b=run(team,'Y',int(r['steps_per_segment']),t,1,256,x[j])
    return dict(team=team,id=r['id'],seg=t,edge=equal(x[j:j+2],a),dense=equal(y[j:j+1],b),max_abs=np.max(abs(y[j:j+1]-b)))
def checks():
    out=[]
    for (_,i,_,n),r in mainrows():
        if n!=128000:continue
        for team in 'CN':
            x,_=raw(team,r)
            for j in [0,20,1884-i,len(x)-1]:
                b=q[i+j-1300];s=x[j]-np.mean(b[:2],axis=0);d=b[1,:2]-b[0,:2]
                sep=norm(d);ang=np.arctan2(d[1],d[0]);z=dict(team=team,id=r['id'],edge=i+j)
                a,b=[grad(s,sep,ang,11,k) for k in 'CN']
                z.update(H=abs(a[0]-b[0]),relative=norm(a[1]-b[1])/norm(a[1]))
                for lab,f in zip('CN',[a,b]):
                    def fn(ds):return grad(s+ds,sep,ang,11,lab)[0]
                    vals=[]
                    for h in (1e-5,2e-6,4e-7):
                        w=np.array([(fn(-2*u)-8*fn(-u)+8*fn(u)-fn(2*u))/(12*u.max())for u in np.diag(scale)*h])
                        vals.append(norm(f[1]-np.r_[w[2:],-w[:2]])/norm(f[1]))
                    z[lab+'fd']=min(vals)
                out.append(z)
    df=write('gradients',out);print('Gradient max',df[['H','relative','Cfd','Nfd']].max().to_dict(),flush=True)
if __name__=='__main__':
    testprobes();checks()
    ls=[(team,r,j)for team in 'CN'for (_,i,_,_),r in mainrows()for j in [0,1883-i]]+[(team,r,j)for team in 'CN'for r in plan if r['study']=='B2' and r['id'].endswith('_px_1e-07_p_128000') for j in [0,19]]
    with mp.get_context('fork').Pool(3) as pool:res=pool.map(job,ls,chunksize=1)
    print(write('replay',res).groupby('team')[['edge','dense','max_abs']].agg(['sum','max','size']))
