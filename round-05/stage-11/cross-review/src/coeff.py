"""Regenerate Hansen coefficients by Cauchy quadrature. See Stage 6 coeff.py."""
from pathlib import Path
import numpy as np, math
def generate(k):
    M=256;E=np.arange(M)*2*np.pi/M
    z=.40*np.exp(1j*E[:,None]);D=1-z*np.cos(E)
    q=(np.cos(E)-z+1j*np.sqrt(1-z*z)*np.sin(E))**2*np.exp(-1j*k*(E-z*np.sin(E)))
    d=lambda j:math.comb(2*j,j)/4**j
    ix=k-2+2*np.arange(17)
    return np.array([2*d(j+1)*d(j-1)*(np.fft.fft((q/D**(2*j+2)).mean(1))/M)[ix].real/.4**ix for j in range(1,11)])
if __name__=='__main__':
    a=np.stack([generate(k) for k in (10,11,12)])
    np.save('src/coeff.npy',a)
    Path('src/table.h').write_text('static const double tbl[3][10][17]={\n'+',\n'.join('{'+',\n'.join('{'+','.join(map(str,r.tolist()))+'}' for r in b)+'}' for b in a)+'};\n')
