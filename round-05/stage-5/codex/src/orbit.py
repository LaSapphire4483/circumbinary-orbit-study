import numpy as np,pandas as pd,json
from pathlib import Path
r=Path('results')
c=json.loads(Path('inputs/v1_calibration.json').read_text());T=c['t_end']; H=T/1500
mu=4*np.pi**2; A=c['a_p_res']; V=(mu/A)**.5
def norm(x):return np.sqrt((x*x).sum(axis=-1))
def kepler(x,t):
    # Complex-step compatible, f and g from eccentric anomaly increment
    R=x[:2];U=x[2:];r0=norm(R);a=1/(2/r0-U@U/mu)
    nu=np.sqrt(mu/a**3);b=R@U/np.sqrt(mu*a); E=nu*t
    for i in range(10):
        E=E-(E-(1-r0/a)*np.sin(E)+b*(1-np.cos(E))-nu*t)/(1-(1-r0/a)*np.cos(E)+b*np.sin(E))
    f=1-a/r0*(1-np.cos(E));g=(r0/a*np.sin(E)+b*(1-np.cos(E)))/nu
    y=f[:,None]*R+g[:,None]*U
    fd=-np.sqrt(mu*a)*np.sin(E)/r0/norm(y);gd=1-a/norm(y)*(1-np.cos(E))
    return np.column_stack((y,fd[:,None]*R+gd[:,None]*U))
