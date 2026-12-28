"""Post-seal local field comparison at *identical* stored edge states. Does not advance time."""
from pathlib import Path
import numpy as np, ctypes as ct, pandas as pd, subprocess, tempfile, os
A=Path(__file__).resolve().parent; S=A.parent
with tempfile.TemporaryDirectory() as wd:
    opts=['-std=c11','-O3','-march=native','-fno-math-errno','-ffp-contract=off','-fno-fast-math','-shared','-fPIC']
    for f,src in [('one','codex/src/flow.c'),('two','neon/src/planet_ephem_s12b.c')]:
        subprocess.run(['gcc',*opts,S/src,'-lm','-lquadmath','-o',Path(wd)/(f+'.so')],check=True)
    D=ct.c_double;DP=ct.POINTER(D)
    class State(ct.Structure):
        _fields_=[(k,D) for k in 'xyuv']
    cf=ct.CDLL(str(Path(wd)/'one.so')).field
    cf.restype=D; cf.argtypes=[State,D,D,ct.c_int,ct.c_int,ct.POINTER(State)]
    nf=ct.CDLL(str(Path(wd)/'two.so')).eval_point_s12b_d
    nf.restype=None;nf.argtypes=[D]*7+[DP,DP]
    bg=np.fromfile(S/'shared/anchors.bin',dtype='<f8').reshape(-1,3,4,2)[::65,:,:,0]
    rows=[]
    for t in pd.read_csv(A/'events.csv').itertuples():
        if t.group not in ('B_C','B_N') or t.arm!='w10':continue
        z=np.load(S.parents[1]/t.source,allow_pickle=False)
        q=z['planet_edges'] if t.group=='B_N' else z['state'][:,:,0]
        for i in range(1,201):
            p=q[i]-.5*(bg[i,0]+bg[i,1]); x,y=bg[i,1,:2]-bg[i,0,:2]
            sep2=x*x+y*y;angle=np.arctan2(y,x)
            out=State();u=cf(State(*p),sep2,angle,10,20,ct.byref(out))
            grad=(D*4)();v=D();nf(*p,np.sqrt(sep2),angle,-1.,ct.byref(v),grad)
            dV=np.array([out.x-grad[2],out.y-grad[3]])
            dA=np.array([out.u+grad[0],out.v+grad[1]])
            rows.append([t.id,1300+i,u,v.value,abs(u-v.value),np.linalg.norm(dV),np.linalg.norm(dA),np.linalg.norm([out.u,out.v]),np.linalg.norm([out.x,out.y])])
    df=pd.DataFrame(rows,columns='id edge H_C H_N abs_dH dv_AUyr da_AUyr2 a_C v_C'.split())
    assert len(df)==4200 and np.isfinite(df.iloc[:,1:]).to_numpy().all()
    df.to_csv(A/'field-differences.csv.gz',index=False,compression=dict(method='gzip',mtime=0))
    v=df.groupby('id').agg({'abs_dH':'max','dv_AUyr':'max','da_AUyr2':'max','a_C':'max','v_C':'max'})
    v.to_csv(A/'field-maxima.csv')
    print(len(df),'edge evaluations',v.max().to_string())
    print(df.nlargest(2,'da_AUyr2').to_string(index=False))
