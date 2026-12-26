"""Exploratory check of the finite reset operation on *exact elliptic propagation*.
Use 60 decimal digits and solve Kepler's equation at each reset, free of timestep error."""
import mpmath as mp, json,csv
from pathlib import Path
from time import time
import pandas as pd
mp.mp.dps=60
from mpmath import mpf as D
row=list(csv.DictReader(open('inputs/v1_16phase_initial_states.csv')))[7]
cal=json.load(open('inputs/v1_calibration.json'),parse_float=D)
mu=4*mp.pi**2; A=cal['a_p_res'];V=mp.sqrt(mu/A)
H=cal['t_end']/1500;T=cal['t_end']
units=[A,A,V,V]
x0=[D(row['p_'+f])-(D(row['s1_'+f])+D(row['s2_'+f]))/2 for f in ['x','y','vx','vy']]
def propagate(x,h):
    i,j,u,v=x
    r0=mp.sqrt(i*i+j*j)
    a=1/(2/r0-(u*u+v*v)/mu)
    n=mp.sqrt(mu/a**3);b=(i*u+j*v)/mp.sqrt(mu*a)
    E=n*h
    for _ in range(10):
        c,s=mp.cos(E),mp.sin(E)
        correction=(E-(1-r0/a)*s+b*(1-c)-n*h)/(1-(1-r0/a)*c+b*s)
        E-=correction
        if abs(correction)<D('1e-50'):break
    else: raise ArithmeticError('Kepler solve')
    c,s=mp.cos(E),mp.sin(E)
    f=1-a/r0*(1-c);g=(r0/a*s+b*(1-c))/n
    X=f*i+g*u;Y=f*j+g*v
    r1=mp.sqrt(X*X+Y*Y)
    df=-mp.sqrt(mu*a)*s/(r0*r1);dg=1-a/r1*(1-c)
    return [X,Y,df*i+dg*u,df*j+dg*v]
def norm(d):return mp.sqrt(sum((a/b)**2 for a,b in zip(d,units)))
def step(lag,amplitudes):
    x=x0[:];p=[[x[0]+amp*A,*x[1:]] for amp in amplitudes]
    L=[D('0')]*2
    for start in range(0,1500,lag):
        h=min(1500-start,lag)*H
        x=propagate(x,h)
        for j,eps in enumerate(amplitudes):
            y=propagate(p[j],h)
            d=[a-b for a,b in zip(y,x)]
            mag=norm(d)
            L[j]+=mp.log(mag/eps)
            p[j]=[a+eps*b/mag for a,b in zip(x,d)]
    assert norm([a-b for a,b in zip(x,propagate(x0,T))])<D('1e-38')
    return [float(v/T) for v in L]
if __name__=='__main__':
    assert time()<float(Path('results/start.txt').read_text())+630
    z=pd.read_csv('results/offsets.csv').query('case=="kepler"')
    out=[]
    for lag in [6,32,1,4]:
        amps=[D('1e-10'),D('1e-12' if lag>4 else '1e-9')]
        for eps,h in zip(amps,step(lag,amps)):
            a=z[(z.lag==lag)&(z.amplitude==float(eps))].iloc[0]
            out.append(dict(lag=lag,eps=float(eps),exact_finite=h,stable_offset=a.offset,abs_change=abs(h-a.offset),ordinary=a.ordinary,tangent=a.tangent))
    b=pd.DataFrame(out)
    b.to_csv('results/analytic_reset.csv',index=False)
    print(b.to_string(index=False,float_format=lambda v:f'{v:.9g}'))
