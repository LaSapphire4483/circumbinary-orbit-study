"""Inputs for paired perturbation experiments. No propagation or scoring here."""
from pathlib import Path
import runpy,numpy as np,hashlib,csv,io,sys
root=Path(__file__).absolute().parent
old=root.parents[1]/'stage-21/shared'
inputs=runpy.run_path(str(old/'build_inputs.py'))
arch={r['id']:r for r in csv.DictReader((old/'starts.csv').open())}
blocks=(old/'starts.bin').read_bytes()
def get(key):
    r=arch[key];o=int(r['offset'])
    b=blocks[o:o+128]
    assert hashlib.sha256(b).hexdigest()==r['sha256']
    return np.frombuffer(b,'<f8').reshape(4,4).copy()
def unit(u):return u/np.linalg.norm(u)
def table(a):
    s=io.StringIO()
    w=csv.DictWriter(s,a[0].keys(),lineterminator='\n')
    w.writeheader();w.writerows(a)
    return s.getvalue().encode()
buf=bytearray();rows=[];plan=[]
for j in (1,3):
    key=f'j{j}_ref'
    v0=get(key)[3]
    a=float.fromhex(arch[key]['alpha_hex'])
    for i in range(-4,5):
        ang=i/400
        label=f'j{j}_'+('m' if i<0 else 'p' if i>0 else 'z')+str(abs(i))
        oldkey={-4:f'j{j}_mS-',0:key,4:f'j{j}_mS+'}.get(i,'')
        arr,el=inputs['shift'](j,ang,0)
        if oldkey:
            assert arr.tobytes()==get(oldkey).tobytes()
            arr=get(oldkey)
        assert float.fromhex(el['alpha_hex'])==a
        state,n,t,va=arr
        b=float(v0@n)
        u=unit(v0-b*n)
        assert 0<b<1 and abs(u@n)<1e-13
        vb=np.sqrt(1-b*b)*t+b*n
        vc=np.sqrt(1-a*a)*u+a*n
        vecs=np.array([state,n,t,u,va,vb,vc,v0],'<f8')
        for x,z,d in [(va,t,a),(vb,t,b),(vc,u,a),(v0,u,b)]:
            assert abs(np.linalg.norm(x)-1)<1e-13 and np.linalg.norm(x-z*np.sqrt(1-d*d)-d*n)<1e-13
        v=vecs.tobytes()
        row=dict(id=label,center=j,history=arch[key]['history'],provider='N',tick=i,dM_deg=ang,old_id=oldkey or '',offset=len(buf),sha256=hashlib.sha256(v).hexdigest(),beta_hex=b.hex(),**el)
        for name,x in zip(['z','n','t','u','T','W','J','F'],vecs):
            for c,y in zip(['x','y','px','py'],x):row[name+'_'+c]=y.hex()
        buf+=v;rows.append(row)
        for k in [0,1]:
            for grid in [96000,128000]:
                arm='r32' if k else 'r00'
                plan.append(dict(run=f'{label}_{grid}_{arm}',id=label,n=grid,arm=arm,remove=k,reference=f'{oldkey}_{grid}_{arm}' if oldkey else ''))
assert len(rows)==18 and len(plan)==72 and len(buf)==4608
assert sum(bool(r['reference']) for r in plan)==24
for name,b in {'starts.bin':bytes(buf),'starts.csv':table(rows),'plan.csv':table(plan)}.items():
    p=root/name
    if sys.argv[1:]==['--write'] and not p.exists():p.write_bytes(b)
    assert p.read_bytes()==b,name
    print(name,len(b),hashlib.sha256(b).hexdigest())
