"""Alternative observable from eccentricity and eccentric anomaly."""
import numpy as np
from pathlib import Path
from collections import Counter
import csv,json
G=4*np.pi**2
def elements(q,mu):
    r=q[:,:2];v=q[:,2:]
    R=np.linalg.norm(r,axis=1);v2=(v*v).sum(axis=1);prod=(r*v).sum(axis=1)
    a=1/(2/R-v2/mu)
    assert np.all(a>0)
    evec=((v2-mu/R)[:,None]*r-prod[:,None]*v)/mu
    e=np.linalg.norm(evec,axis=1)
    peri=np.arctan2(evec[:,1],evec[:,0])
    es=prod/np.sqrt(mu*a)
    E=np.arctan2(es,1-R/a)
    lon=np.where(e<1e-8,np.arctan2(r[:,1],r[:,0])-2*es,peri+E-es)
    return e,peri,lon
def observe(q,H):
    centre=q[:,:2].mean(axis=1)
    e,p,_=elements(q[:,3]-centre,G)
    assert np.min(e)>1e-10
    _,_,l=elements(q[:,2]-centre,G*1.03)
    theta=np.degrees(np.unwrap(2*(p-l)))
    t=np.arange(len(q))*H
    y=theta-np.median(theta[(t>=6000)&(t<=12000)])
    hit=(abs(y)>180)&(t>6000)
    def first(v,off=0):
        return int(np.flatnonzero(v)[0]+off) if v.any() else -1
    med=np.median(np.stack([y[2:],y[1:-1],y[:-2]]),axis=0)
    return first(hit),first(hit[:-2]&hit[1:-1]&hit[2:]),first((t[1:-1]>6000)&(abs(med)>180),1),np.sum(hit[:-1]&~hit[1:])
