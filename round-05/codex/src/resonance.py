"""Exploratory check for the 11:2 inner commensurability, selected post hoc.
Compute angle from unwrapped actual polar longitudes and the slow eccentricity vector.
Short period motion in polar longitude is removed by smoothing, with no Kepler fit."""
from check import *
def seeds():
    for kind in ['orbits','sensitivity']:
        with open('pilot/'+kind+'.csv') as file:
            for row in csv.DictReader(file):
                b,e,dt,x,vx,vy,res=[float(row.get(k,'0')) for k in ['ab','e','dt','x','vx','vy','root_resid']]
                if dt!=.000125 or e<.1 or res>5e-5:continue
                v=math.sqrt(mu/b)
                yield kind,('ref' if b>.098 else 'end'),e,np.array([[-b/2,0,0,-v/2],[b/2,0,0,v/2],[x,0,vx,vy]])
    for frac in [.75,1]:
        t,q=load('I2_07_250')
        yield 'I2_07_250',str(frac),-1,q[round(frac*(len(t)-1)),:3]
def test(args):
    kind,sep,e,ic,dt=args
    s=simcart(ic,dt)
    p=s.particles[2]
    # Binary motion is Keplerian with the outer perturber off and a massless planet.
    r=ic[1]-ic[0];b=1/(2/np.linalg.norm(r[:2])-np.linalg.norm(r[2:])**2/mu)
    nb=np.sqrt(mu/b**3); lb0=np.arctan2(r[1],r[0])
    t=np.arange(24000)*.004;a=[]
    for j in range(len(t)):
        if j:s.steps(round(.004/dt));s.synchronize()
        a.append((p.x,p.y,p.vx,p.vy))
    a=np.asarray(a);z=vec(a)
    phi=np.unwrap(np.angle(a[:,0]+1j*a[:,1]))
    # Remove uniform motion first, so Gaussian filter does not distort endpoint trends.
    pm=np.polyval(np.polyfit(t,phi,1),t)
    reg=(t>1)&(t<95)
    out={}
    for sigma in (0.08,.16):
        lp=gaussian_filter1d(phi-pm,sigma/.004)+pm
        pe=np.unwrap(np.angle(gaussian_filter1d(z,sigma/.004)))
        psi=11*lp-2*(lb0+nb*t)-9*pe
        sig=str(round(100*sigma))
        out['span'+sig]=np.ptp(psi[reg])*180/np.pi
    def slope(x):return np.polyfit(t[reg],x[reg],1)[0]
    g=slope(pe);q=slope(lp)
    ef=np.average(z*np.exp(-1j*g*t),weights=np.hanning(len(z)))
    slow=psi[reg];v=np.diff(slow[::75])
    return dict(kind=kind,sep=sep,e_target=e,dt=dt,b=b,e_mag=abs(ef),g=g,nphi=q,nb=nb,
                drift112=slope(psi),drift51=5*q-nb-4*g,drift61=6*q-nb-5*g,
                turns=np.ptp(slow)/(2*np.pi),rev=sum(v[:-1]*v[1:]<0),**out)
if __name__=='__main__':
    with Pool(4) as pool: rows=pool.map(test,[(*x,d) for x in seeds() for d in [.000125,.0000625]])
    write('angle_screen',rows)
    for r in rows[::2]:print(r['kind'],r['sep'],r['e_target'],*(round(r[k],5) for k in ['e_mag','g','drift112','turns','rev']))
