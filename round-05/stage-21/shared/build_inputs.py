"""Stage 21 starts only. Kepler element changes at boundary 1720. No forward response calculation."""
import csv,io,hashlib,sys
from pathlib import Path
import numpy as np
import mpmath as mp
mp.mp.dps=64
here=Path(__file__).resolve().parent
f=here.parents[1]
src=f/'stage-18/shared'
base=np.fromfile(src/'states.bin','<f8').reshape(-1,4)[::33]
stars=np.fromfile(f/'stage-15/shared/anchors.bin','<f8').reshape(-1,3,4,2)[220*65,:2,:,0]
assert base.shape==(4,4)
cm=[(mp.mpf(float(x))+float(y))/2 for x,y in zip(*stars)]
centers=list(csv.DictReader((src/'centers.csv').open()))
pairs=list(csv.DictReader((src/'pairs.csv').open()))
names=('x','y','px','py')
def vec(r,k):return np.array([float.fromhex(r[k+'_'+s]) for s in names])
def u(v):return v/np.linalg.norm(v)
def rot(theta):
    c,s=mp.cos(theta),mp.sin(theta)
    return lambda x,y:(c*x-s*y,s*x+c*y)
def el(state):
    x,y,p,q=[mp.mpf(float(z))-c for z,c in zip(state,cm)]
    r=mp.hypot(x,y);mu=4*mp.pi**2;h=x*q-y*p
    a=1/(2/r-(p*p+q*q)/mu)
    e=mp.sqrt(1-h*h/(mu*a))
    w=mp.atan2(-p*h/mu-y/r,q*h/mu-x/r)
    E=mp.atan2((x*p+y*q)/mp.sqrt(mu*a),1-r/a)
    return a,e,w,E-e*mp.sin(E),mp.atan2(y,x)
def diff(x):return mp.atan2(mp.sin(x),mp.cos(x))
def shift(j,Mdeg,Wdeg):
    state=base[j].copy();a,e,w,M,angle=el(state)
    dM=mp.radians(Mdeg);dw=mp.radians(Wdeg)
    original=Mdeg==0 and Wdeg==0
    if not original:
        E=mp.findroot(lambda z:z-e*mp.sin(z)-(M+dM),M+dM)
        c,s=mp.cos(E),mp.sin(E);h=mp.sqrt(1-e*e)
        p=2*mp.pi/mp.sqrt(a)/(1-e*c);turn=rot(w+dw)
        rp=turn(a*(c-e),a*h*s)+turn(-p*s,p*h*c)
        state=np.array([float(v+b)for v,b in zip(rp,cm)])
    a1,e1,w1,M1,angle1=el(state)
    assert max(abs(a-a1),abs(e-e1),abs(diff(w1-w-dw)),abs(diff(M1-M-dM)))<mp.mpf('2e-14')
    r=centers[j];n=vec(r,'n');t=vec(r,'t');alpha=float(r['alpha'])
    direct=next(d for d in pairs if int(d['center'])==j and d['direction']=='direct')
    v=vec(direct,'v')
    if not original:
        # First turn the orbital frame. Apply the least rotation aligning the old and new normals.
        turn=rot(angle1-angle)
        def both(z):return np.array(turn(*z[:2])+turn(*z[2:]),float)
        point=(state-stars.mean(0))/np.repeat([.3,2*np.pi/np.sqrt(.3)],2)
        new=u(np.r_[point[:2]/np.linalg.norm(point[:2])**3,point[2:]])
        old=both(n);k=np.outer(new,old)-np.outer(old,new)
        assert old@new>.95
        tangent=(np.eye(4)+k+(k@k)/(1+old@new))@both(t)
        n=new;t=u(tangent-(tangent@n)*n)
        v=np.sqrt(1-alpha**2)*t+alpha*n
    assert abs(v@n-alpha)<2e-14 and abs(t@n)<2e-14
    assert abs(np.linalg.norm(v)-1)<2e-14 and np.linalg.norm(v-n*alpha-t*np.sqrt(1-alpha**2))<2e-14
    return np.array([state,n,t,v],'<f8'),dict(a=float(a1),e=float(e1),varpi_deg=float(mp.degrees(w1)),M_deg=float(mp.degrees(M1)),alpha_hex=alpha.hex())
def table(rows):
    h=io.StringIO();out=csv.DictWriter(h,rows[0].keys(),lineterminator='\n')
    out.writeheader();out.writerows(rows);return h.getvalue().encode()
def make():
    points=[];buf=bytearray();plan=[]
    for j in range(4):
        shifts=[('ref',0,0)]
        if j%2==1:
            shifts+=[('mS-',-.01,0),('mS+',.01,0),('mL-',-9,0),('mL+',9,0),('w-',0,-45),('w+',0,45)]
        for tag,M,W in shifts:
            x,info=shift(j,M,W);b=x.tobytes();name=f'j{j}_{tag}'
            row=dict(id=name,center=j,history=centers[j]['seed'],provider=centers[j]['source'],phase=tag,dM=M,dvarpi=W,dphi10=10*M+2*W,dtheta=2*W,**info,offset=len(buf),sha256=hashlib.sha256(b).hexdigest())
            for label,a in zip(('z','n','t','v'),x):
                for col,z in zip(names,a):row[label+'_'+col]=z.hex()
            buf+=b;points.append(row)
            models=([0,1,4,8,16,24,32] if tag=='ref' else [0,16,32])
            for steps in (96000,128000):
                for model in models+(['early','late'] if tag=='ref' and j%2==1 else []):
                    pulse=isinstance(model,str)
                    key=model if pulse else 'r%02d'%model
                    reuse=tag=='ref'and model in (0,16,32)and not (model==16 and j%2==1)
                    plan.append(dict(run=f'{name}_{steps}_{key}',id=name,n=steps,arm=key,lambda32='' if pulse else model,allow_s20_reuse=int(reuse)))
    assert (len(points),len(plan),sum(1-x['allow_s20_reuse'] for x in plan))==(16,136,116)
    return {'starts.bin':bytes(buf),'starts.csv':table(points),'plan.csv':table(plan)}
if __name__=='__main__':
    for name,b in make().items():
        file=here/name
        if sys.argv[1:]==['--write'] and not file.exists():file.write_bytes(b)
        assert file.read_bytes()==b,name
        print(name,len(b),hashlib.sha256(b).hexdigest())
