"""Frozen event and censoring rules. Edge years or segment-centre years."""
import numpy as np
def event(z,t):
    mask=(t>=6000)&(t<=12000)
    theta=np.unwrap(np.angle(z*z))
    distance=np.degrees(abs(theta-np.median(theta[mask])))
    hit=np.flatnonzero((t>6000)&(distance>180))
    return (float(t[hit[0]]) if len(hit) else np.nan), distance[mask].max(),distance.max()
def contrast(base,arm,cut):
    b=np.isfinite(base) and base<=cut
    a=np.isfinite(arm) and arm<=cut
    if b and a:return 'observed',arm-base
    if b:return 'lower',cut-base
    if a:return 'upper',arm-cut
    return 'unknown',np.nan
def strong(kind,value):
    return kind in ('observed','lower') and value>1500
