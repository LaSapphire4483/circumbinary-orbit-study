"""Proposed inputs and run list only. No propagation, estimates or outcomes."""
from pathlib import Path
import csv, math, struct, hashlib
def sha(r):return hashlib.sha256(r).hexdigest()
def save(name,rs):
    with open(name+'.csv','w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rs[0]));w.writeheader();w.writerows(rs)
scales=[.3,.3]+[2*math.pi/math.sqrt(.3)]*2
raw=Path('starts.bin').read_bytes()
assert sha(raw)=='0b4330f7bea34c0e89a89b08434b6c833c9c6ed7b8f2f6932105b3649d93b2bc'
base=list(csv.DictReader(open('starts.csv')))
short=[]; jobs=[];buf=bytearray()
for k,r in enumerate(base):
    key=f"{r['seed']}_{r['edge']}_{r['through_edge_solver']}"
    t=int(r['edge']);values=struct.unpack_from('<4d',raw,32*k)
    assert r['row_sha256']==sha(struct.pack('<4d',*values))
    def add(plan,finish,idx,tag,uid):
        for n in [96000,128000]:
            jobs.append(dict(id=key+'_'+uid+'_'+str(n),study=plan,arm='Y',seed=r['seed'],start=t,stop=finish,
                source=r['through_edge_solver'],source_steps=128000,base_offset=k*32,file=tag,offset=idx,
                steps_per_segment=n,total_steps=(finish-t)*n,native_for=r['through_edge_solver'] if plan=='B1' and n==128000 else ''))
    add('B1',1900,32*k,'starts.bin','base')
    if t!=1720:continue
    for j,name in enumerate(['x','y','px','py']):
        for eps in [1e-8,1e-7]:
            h=eps*scales[j]
            for sign in [-1,1]:
                pos=len(buf);vals=list(values);vals[j]=values[j]+sign*h
                row=struct.pack('<4d',*vals);assert sum(a!=b for a,b in zip(values,vals))==1
                shift=(vals[j]-values[j])/scales[j]
                assert abs(shift/(sign*eps)-1)<4e-8
                buf.extend(row)
                short.append(dict(base=key,base_offset=k*32,axis=name,epsilon=eps,sign=sign,offset=pos,
                    h=h.hex(),actual_normalized_shift=shift,x=vals[0].hex(),y=vals[1].hex(),px=vals[2].hex(),py=vals[3].hex(),row_sha256=sha(row)))
                add('B2',1740,pos,'perturbed.bin',name+'_'+str(eps)+('_m' if sign<0 else '_p'))
assert len(set(r['row_sha256'] for r in short))==64 and len(buf)==2048
assert len(set(r['id'] for r in jobs))==144
Path('perturbed.bin').write_bytes(buf);save('perturbed',short);save('plan',jobs)
print('Axes, signed directions and sizes:',len(short),'unique inputs, sha256',sha(buf))
for study,m,n in [('B1',16,250880000),('B2',128,286720000)]:
    rows=[r for r in jobs if r['study']==study];assert len(rows)==m and sum(r['total_steps'] for r in rows)==n
    print(study,m,'paths per team,',n,'steps')
for who in ['C','N']:assert sum(r['native_for']==who for r in jobs)==4
print('Total per team:',sum(r['total_steps'] for r in jobs),'steps. No integrations.')
