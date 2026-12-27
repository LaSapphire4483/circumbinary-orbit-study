"""Independent quadrature in eccentric anomaly. Compare with the series and a two-angle point-mass integral."""
from core import *
from coeff import generate
coef=np.load('src/coeff.npy')
def harmonics(e,h,k,m=512,calc_direct=True):
    E=2*np.pi*(np.arange(m)+.333)/m
    M=E-e*np.sin(E);r=1-e*np.cos(E);z=np.cos(E)-e+1j*np.sqrt(1-e**2)*np.sin(E)
    complex_angle=(z/r)**2*np.exp(-1j*k*M)
    d=lambda j:math.comb(2*j,j)/4**j
    terms=[2*d(j+1)*d(j-1)*np.mean((h/r)**(2*j)*complex_angle.real) for j in range(1,11)]
    if not calc_direct:return np.cumsum(terms),np.nan
    beta=2*np.pi*(np.arange(m//4)+.21)/(m//4)
    x=h*np.exp(1j*beta[:,None])
    V=.5/abs(z-x)+.5/abs(z+x)-1/r
    return np.cumsum(terms),2*np.mean(V*r*np.cos(k*M-2*beta[:,None]))
def series(e,h,k,L=20):
    return e**(k-2)*sum(h**(2*j+2)*np.polynomial.polynomial.polyval(e*e,t) for j,t in enumerate(coef[k-10,:L//2]))
if __name__=='__main__':
    q=history(6,1467)[1451:1468]
    zz,a=measures(q);hs=.5*np.linalg.norm(q[:,1,:2]-q[:,0,:2],axis=1)/a[:,0]
    rows=[]
    for i,(e,h) in enumerate(zip(abs(zz[:,0]),hs)):
        b,coarse=harmonics(e,h,11,256)
        c,ref=harmonics(e,h,11,512)
        v=dict(edge=i+1451,e=e,h=h,ref=ref,grid=abs(ref-coarse),difference=abs(c[9]/c[2]-1))
        for L in [6,8,10,20]:
            v[f'A{L}']=c[L//2-1]
            v[f'residual{L}']=abs(c[L//2-1]/ref-1)
            v[f'series{L}']=series(e,h,11,L)
        rows.append(v)
    a=pd.DataFrame(rows)
    archive=pd.read_csv('inputs/reference_amplitude.csv',float_precision='round_trip')
    a['S7']=archive.relative_to_Neon6_20
    a['err']=abs(a.difference/a.S7-1)
    a.to_csv('part1/amplitudes.csv',index=False)
    rel=a.grid/abs(a.A6-a.A20)
    print('difference min median max',a.difference.min(),a.difference.median(),a.difference.max())
    print('relative discrepancy with S7, grid/signal, order20 residual',a.err.max(),rel.max(),a.residual20.max())
    assert a.err.max()<.05 and abs(a.difference.median()/a.S7.median()-1)<.01 and rel.max()<1e-5
    assert (a.residual20<a.residual6).all()
    assert max(abs(a.A20/a.series20-1))<1e-8
