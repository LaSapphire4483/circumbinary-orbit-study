"""Exploratory ordering only. Run from this directory, or set REPO to the checkout."""
from pathlib import Path
import csv, os, hashlib
import numpy as np
root=Path(os.environ.get("REPO","../project-r05"))
base=root/'round-05/stage-3/neon'
for line in (base/'seal_final.txt').read_text().splitlines():
    h,name=line.split(None,1)
    assert hashlib.sha256((root/name).read_bytes()).hexdigest()==h
rows=list(csv.DictReader((base/'data/taskB_b3_shadow_chaos.csv').open()))
out=[]
for row in rows:
    i=int(row['phase_idx'])
    if not float(row['dx_pert_au']): continue
    ref=next(a for a in rows if int(a['phase_idx'])==i and not float(a['dx_pert_au']))
    def read(rec):
        return np.load(base/'data/timeseries'/f"taskB_b3_p{i}_{rec['variant']}.npz")
    a=read(ref); b=read(row); t=a['t_yr']
    assert np.array_equal(t,b['t_yr'])
    dr=np.hypot(a['px']-b['px'],a['py']-b['py'])
    assert abs(dr[-1]-float(row['dr_end_au']))<1e-12
    def unlock(rec,track):
        angle=np.degrees(np.unwrap(np.angle((track['X']+1j*track['Y'])**2)))
        center=np.median(angle[(t>=6000)&(t<=12000)])
        index=np.flatnonzero((t>6000)&(np.abs(angle-center)>180))
        assert len(index) and abs(t[index[0]]-float(rec['t_unlock_est_yr']))<1e-5
        return t[index[0]]
    event=min(unlock(ref,a),unlock(row,b))
    res=dict(phase=i,dx_AU=row['dx_pert_au'],cadence_yr=round(float(np.median(np.diff(t))),3),earlier_unlock_est_yr=round(event,1))
    for d in [.03,.1,.2]:
        ii=np.flatnonzero(dr>=d)
        res[f'first_sample_ge_{d}_AU_yr']=round(float(t[ii[0]]),1) if len(ii) else None
        res[f'lead_{d}_AU_yr']=round(float(event-t[ii[0]]),1) if len(ii) else None
    out.append(res)
with open('timing.csv','w') as f:
    w=csv.DictWriter(f,fieldnames=out[0],lineterminator="\n");w.writeheader();w.writerows(out)
