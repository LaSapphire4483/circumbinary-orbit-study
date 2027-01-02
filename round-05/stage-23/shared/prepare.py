"""Public inputs only. Stage 23 of Round 5. No integrations or responses."""
from pathlib import Path
import hashlib, numpy as np, csv, sys, runpy
d=Path(__file__).absolute().parent
base=d.parents[1]
prev=base/'stage-22/shared'
method=runpy.run_path(str(base/'stage-21/shared/build_inputs.py'))
idx={r['id']:r for r in csv.DictReader((prev/'starts.csv').open())}
raw=(prev/'starts.bin').read_bytes()
def ref(key):
    r=idx[key];off=int(r['offset']);v=raw[off:off+256]
    assert hashlib.sha256(v).hexdigest()==r['sha256']
    return np.frombuffer(v,'<f8').reshape(8,4)[:2].copy()
n0=ref('j1_z0')[1]
def make():
    buf=bytearray();starts=[];plan=[]
    for i in range(17):
        tag=f'c{i:02d}';angle=i/6400
        arr,el=method['shift'](1,angle,0)
        src={0:'j1_z0',16:'j1_p1'}.get(i,'')
        if src: assert arr[:2].tobytes()==ref(src).tobytes()
        r=np.array([arr[0],arr[1],n0],'<f8')
        assert np.max(abs(np.linalg.norm(r[1:],axis=1)-1))<2e-14
        record=dict(id=tag,i=i,dM_deg=angle,source=src,offset=len(buf),sha256=hashlib.sha256(r.tobytes()).hexdigest())
        record.update({k:el[k] for k in ('a','e','varpi_deg','M_deg')})
        for v,label in zip(r,['z','n','n0']):
            for name,x in zip(['x','y','px','py'],v):record[f'{label}_{name}']=x.hex()
        starts.append(record);buf+=r.tobytes()
        for arm in (['R','X','E','L'] if i%4==0 else ['R','X']):
            for steps in (96000,128000):
                old=''
                if src and arm in ('R','X'):old=f'{src}_{steps}_'+('r00'if arm=='R'else 'r32')
                plan.append(dict(run=f'{tag}_{steps}_{arm}',id=tag,n=steps,arm=arm,reference=old))
    assert len(buf)==1632 and len(plan)==88 and sum(bool(r['reference']) for r in plan)==8
    return {'starts.bin':bytes(buf),'starts.csv':method['table'](starts),'plan.csv':method['table'](plan)}
if __name__=='__main__':
    for name,x in make().items():
        p=d/name
        if sys.argv[1:]==['--write'] and not p.exists():p.write_bytes(x)
        assert p.read_bytes()==x,name
        print(name,len(x),hashlib.sha256(x).hexdigest())
