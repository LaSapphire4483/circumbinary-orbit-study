"""Create immutable inputs for the restricted three-mass ephemeris. Use binary64 archive constants exactly."""
from decimal import Decimal as D, getcontext
from pathlib import Path
import numpy as np, json, hashlib
src=Path('../../stage-11/codex/inputs')
getcontext().prec=65
qfile=src/'p2_p09_L20_w11_1000_tol13.npz'
config=src/'v1_calibration.json'
v=json.loads(config.read_text())
H=D.from_float(v['t_end']/1500)
tau=D.from_float(v['tau_ab_4b_cal'])
z=np.load(qfile)
assert abs(z['time'][70]-1300*float(H))<1e-8
start=z['states'][70,:3,:]
def literal(v):
    h=float(v)
    return '{'+h.hex()+','+float(v-D.from_float(h)).hex()+'}'
def header():
    f=H/(2*tau)
    p=dict(ep_H=H,ep_mu=D.from_float(float(4*np.pi**2)),ep_m=D.from_float(0.03),ep_kx=f.exp(),ep_kv=(-f/2).exp())
    return '// From model.py. Units AU, Julian year, solar mass. Binary64 input lifted exactly.\n'+''.join('static const dd '+k+' = '+literal(x)+';\n' for k,x in p.items())+'static const dd ep_start[12] = {\n'+',\n'.join(literal(D.from_float(x)) for x in start.reshape(-1))+'};\n'
if __name__=='__main__':
    out=Path('model.h')
    if out.exists():assert header()==out.read_text()
    else:out.write_text(header())
    for f in [config,qfile]:print(hashlib.sha256(f.read_bytes()).hexdigest(),str(f))
