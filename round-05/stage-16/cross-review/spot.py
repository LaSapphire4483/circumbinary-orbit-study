from common import *
def job(item):
    k,j=item;team,arm,s,n=k
    if j<0:e,y=get(arm,team,n,True);x,o,m,t=e[-2:],y[-1:],64,1499
    else:
        e,y=data(*k);x,o,m,t=e[j:j+2],y[j:j+1],256,1500+j
    ed,den=run(team,arm,n,t,1,m,x[0])
    return dict(**key(k),leg=t,cadence=m,edge_bits=equal(x,ed),sample_bits=equal(o,den),
                edge_diff=np.max(abs(x-ed)),sample_diff=np.max(abs(o-den)))
def gradient_checks():
    rows=[]
    for k in cases():
        x,_=data(*k)
        for j in (0,100,200,300,383,400):
            b=q[200+j];state=x[j]-b[:2].mean(axis=0)
            d=b[1,:2]-b[0,:2];sep=np.linalg.norm(d);beta=np.arctan2(d[1],d[0])
            for h in (10,11):
                f=grad(state,sep,beta,h,'C');g=grad(state,sep,beta,h,'N')
                z=dict(**key(k),edge=j+1500,harmonic=h,H=abs(f[0]-g[0]),relative=np.linalg.norm(f[1]-g[1])/np.linalg.norm(f[1]))
                for label,v in zip('CN',[f[1],g[1]]):
                    def fn(u):return grad(state+u,sep,beta,h,label)[0]
                    residual=[]
                    for step in (1e-5,2e-6,4e-7):
                        w=np.array([(fn(-2*r)-8*fn(-r)+8*fn(r)-fn(2*r))/(12*r.max())for r in np.diag(units)*step])
                        residual.append(np.linalg.norm(v-np.r_[w[2:],-w[:2]])/np.linalg.norm(v))
                    z[label+'fd']=min(residual)
                rows.append(z)
    t=write('gradients',rows);print('L20',len(t),t[['H','relative','Cfd','Nfd']].max().to_dict(),flush=True)
if __name__=='__main__':
    from16(); replay.testprobes();gradient_checks()
    jobs=[(k,j) for k in cases() for j in ([0,199,399]+([-1] if k[2]==k[0]+str(k[3]//1000) else []))]
    with replay.get_context('fork').Pool(3) as pool:r=pool.map(job,jobs,chunksize=1)
    v=write('restarts',r)
    print(v.groupby('solver')[['edge_bits','sample_bits','edge_diff','sample_diff']].agg(['sum','size','max']))
