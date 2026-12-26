"""Compare reconstructed k=11 spatial coefficients on the very same phase-6 path."""
import ast
from pathlib import Path
import numpy as np,pandas as pd
def table(path):
    a=Path(path).read_text().split('=',1)[1].split(';',1)[0].replace('{','[').replace('}',']')
    return np.array(ast.literal_eval(a))
n=table('../neon/src/hansen_coeffs_v2.h')
c=table('../codex/src/table.h')
assert n.shape==(3,41,19) and c.shape==(10,17)
q=np.load('../neon/data/p2_states/late_own_p06_w0_tol13.npz')['states'][1451-1230:1467-1230+1]
sep=np.linalg.norm(q[:,1,:2]-q[:,0,:2],axis=1)
x,y,u,v=(q[:,3]-q[:,:2].mean(axis=1)).T
r=np.hypot(x,y);gm=4*np.pi**2
a=1/(2/r-(u*u+v*v)/gm); h=x*v-y*u
z=(v*h/gm-x/r)**2+(-u*h/gm-y/r)**2
R=sep/a
ang=2*z/.2025-1
nk=z**4.5*sum(b*R**(2*j+2)*np.polynomial.chebyshev.chebval(ang,n[j,11+8]) for j,b in enumerate([3/16,5/256,105/32768]))
res=dict(edge=np.arange(1451,1468),r_over_a=R,e=np.sqrt(z),Neon6=nk)
for L in [6,8,10,20]:
    ck=z**4.5*sum((R/2)**(2*j+2)*np.polynomial.polynomial.polyval(z,c[j]) for j in range(L//2))
    res[f'Codex{L}']=ck
    res[f'relative_to_Neon6_{L}']=ck/nk-1
    print('Codex',L,'vs Neon6 relative min,median,max',min(ck/nk-1),np.median(ck/nk-1),max(ck/nk-1))
pd.DataFrame(res).to_csv('amplitude.csv',index=False)
# Two nested periodic trapezoidal rules at fixed osculating e and separation.
# Use eccentric anomaly and dM/dE as the weight. The central term integrates out.
def project(e,R,n):
    E=(np.arange(n)+.5)*(2*np.pi/n)
    M=E-e*np.sin(E)
    x=np.cos(E)-e;y=np.sqrt(1-e**2)*np.sin(E)
    b=(np.arange(n//4)+.5)*(8*np.pi/n)
    u=.5*R*np.cos(b)[:,None];v=.5*R*np.sin(b)[:,None]
    s=.5/np.hypot(x-u,y-v)+.5/np.hypot(x+u,y+v)-1/(1-e*np.cos(E))
    return 2*np.mean(s*np.cos(11*M-2*b[:,None])*(1-e*np.cos(E)))
for m in [256,512]:
    res['proj'+str(m)]=np.array([project(e,y,m) for e,y in zip(np.sqrt(z),R)])
exact=res['proj512']
print('projection grid max absolute gap',abs(exact-res['proj256']).max())
for key in ['Neon6','Codex6','Codex8','Codex10','Codex20']:
    diff=abs(res[key]/exact-1)
    print(key,'relative residual median, max',np.median(diff),np.max(diff))
    res[key+'_relresid']=diff
pd.DataFrame(res).to_csv('amplitude.csv',index=False)
