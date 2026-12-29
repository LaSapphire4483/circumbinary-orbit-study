"""Check all proposed Stage 17 starts and optionally the Stage 16 source arrays."""
from pathlib import Path
from hashlib import sha256
from itertools import product
import csv,struct,sys
here=Path(__file__).resolve().parent
blob=(here/'starts.bin').read_bytes()
assert len(blob)==256 and sha256(blob).hexdigest()=='0b4330f7bea34c0e89a89b08434b6c833c9c6ed7b8f2f6932105b3649d93b2bc'
rows=list(csv.DictReader((here/'starts.csv').open()))
assert len(rows)==8
for k,(t,seed,code) in enumerate(product([1720,1800],['C128','N96'],'CN')):
    r=rows[k]; b=blob[32*k:32*(k+1)]
    assert (int(r['edge']),r['seed'],r['through_edge_solver'])==(t,seed,code)
    assert r['arm']=='Y' and int(r['steps_since_1500'])==128000 and int(r['offset'])==32*k
    assert struct.pack('<4d',*[float.fromhex(r[q]) for q in ('x','y','px','py')])==b
    assert sha256(b).hexdigest()==r['row_sha256']
    origin=f'codex/data/Y_{seed}_128000.npz' if code=='C' else f'neon/data/b_states/b16_Y_{seed}_fut128000.npz'
    assert origin==r['origin']
    if len(sys.argv)>1:
        import numpy as np
        p=Path(sys.argv[1])/origin
        assert sha256(p.read_bytes()).hexdigest()==r['file_sha256']
        with np.load(p,allow_pickle=False) as z:
            key='state' if code=='C' else 'planet_edges';dense='dense' if code=='C' else 'planet_dense'
            assert b==z[key][t-1500].tobytes()==z[dense][t-1501,255].tobytes()
print('Verified 8 unique indexed rows from binary and hex'+(' with 8 edge/dense matches in the original arrays.' if len(sys.argv)>1 else '. Original arrays not checked.'))
