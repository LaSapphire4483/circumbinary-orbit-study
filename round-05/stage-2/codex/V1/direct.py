"""Own four-body solver. Shared phase definitions and classification only."""
from orbit import simcart,cart,kick,vec,mu
import numpy as np, math,time,json,hashlib,sys,os,csv
from pathlib import Path
from multiprocessing import Pool
def rates(q):
    bc=q[:,:2].mean(axis=1)
    r=q[:,1]-q[:,0]
    b=1/(2/np.linalg.norm(r[:,:2],axis=1)-np.sum(r[:,2:]**2,axis=1)/mu)
    xv=q[:,3]-bc
    x,y,vx,vy=xv.T
    radius=np.hypot(x,y)
    a=1/(2/radius-(vx*vx+vy*vy)/(mu*1.03))
    k=1-radius/a;l=(x*vx+y*vy)/np.sqrt(mu*1.03)
    E=np.arctan2(l,k)
    f=np.arctan2(np.sqrt(np.maximum(0.,1-k*k-l*l))*np.sin(E),np.cos(E)-np.hypot(k,l))
    lm=np.angle((x+1j*y)*np.exp(1j*(E-l-f)))
    z=vec(q[:,2]-bc)*np.exp(-1j*lm)
    v=q[:,2]-bc
    ap=1/(2/np.hypot(v[:,0],v[:,1])-np.sum(v[:,2:]**2,axis=1)/mu)
    return b,z,ap
def run(job):
    idx,h,deadline=job
    if time.time()>=deadline-90:return 'unrun'
    start=time.time();step=h*1e-6
    c=json.loads(Path('models/cal.json').read_text())
    T=c['t_end']
    ic=np.load('models/starts.npy')[idx]
    s=simcart(ic,step);s.ri_whfast.corrector=11
    ts=[s.t];q=[cart(s)];n=0
    status='finished';key=f'{idx:02d}_{h:g}'
    fn=Path('direct')/(key+'.npz')
    if fn.exists():return 'existing'
    for j in range(1500):
        if time.time()>deadline-8:
            status='timeout';break
        m=round((j+1)*T/(step*1500))-n
        delta=step*m/(2*c['tau_ab_4b_cal'])
        try:
            kick(s,delta);s.steps(m);s.synchronize();kick(s,delta)
        except Exception as err:
            status='error_'+type(err).__name__;break
        n+=m
        st=cart(s);q.append(st);ts.append(s.t)
        if not np.isfinite(st).all():
            status='invalid';break
        if (j+1)%3==0:
            b,z,ap=rates(st[None,:,:])
            if abs(z[0])>=.9 or ap[0]<=0 or ap[0]>5*c['a_p_res'] or ap[0]*(1-abs(z[0]))<1.2*b[0]:
                status='disrupted';break
    q=np.array(q)
    np.savez_compressed(fn,t=ts,q=q,step=step,idx=idx,status=status,cost=time.time()-start)
    print('stored',key,round(time.time()-start,2),flush=True)
    return status
def main():
    for line in Path('models.sha256').read_text().splitlines():
        dig,fn=line.split()
        assert hashlib.sha256(Path(fn).read_bytes()).hexdigest()==dig
    assert len(list(csv.DictReader(open('models/predictions.csv'))))==32
    deadline=int(Path('start.utc').read_text())+18*60
    print('direct start',time.time(),'remaining',round(deadline-time.time()),flush=True)
    with Pool(4) as pool:
        pool.map(run,[(i,125,deadline) for i in range(16)],chunksize=1)
    if time.time()+210<deadline:
        run((0,62.5,deadline))
    print('direct end',time.time(),flush=True)
if __name__=='__main__':main()
