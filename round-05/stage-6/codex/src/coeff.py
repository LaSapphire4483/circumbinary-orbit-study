"""Complex Cauchy/Taylor coefficients of the osculating k=11, m=2 counterterm."""
import math, numpy as np
from pathlib import Path
M=256
E=np.arange(M)*2*np.pi/M
z=.40*np.exp(1j*E[:,None])
D=1-z*np.cos(E)
q=((np.cos(E)-z+1j*np.sqrt(1-z*z)*np.sin(E))**2)*np.exp(-11j*(E-z*np.sin(E)))
d=lambda k:math.comb(2*k,k)/4**k
terms=[]
for j in range(1,11):
    # alpha^(2j), after including the eccentric-anomaly Jacobian
    coeff=np.fft.fft((q/D**(2*j+2)).mean(1))/M
    k=9+2*np.arange(17)
    terms.append(2*d(j+1)*d(j-1)*coeff[k].real/.4**k)
a=np.array(terms)
np.savetxt('inputs/weights.csv',a,delimiter=',')
Path('src/table.h').write_text('static const double tab[10][17]={\n'+',\n'.join('{'+','.join(map(str,row.tolist()))+'}' for row in a)+'};\n')
print('first leading terms',a[:3,0])
