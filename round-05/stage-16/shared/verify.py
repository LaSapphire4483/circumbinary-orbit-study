"""Validate the 1500 exchange. Read only existing inputs. No propagation."""
from pathlib import Path
import csv,hashlib,io
import numpy as np
root=Path(__file__).resolve().parents[1]
def digest(v):return hashlib.sha256(v).hexdigest()
def extract():
    buf=bytearray()
    table=io.StringIO()
    w=csv.writer(table,lineterminator='\n');w.writerow(['seed','arm','producer','source_steps','offset','x','y','px','py','state_sha256','archive','archive_sha256'])
    for group,arm in [('Y','drop11'),('D','both')]:
        for team in ('C','N'):
            for n in (96000,128000):
                new,old=('codex','codex') if team=='C' else ('neon','neon')
                base=root.parent
                file=base/'stage-15'/new/'data'/(f'{arm}_{n}.npz' if team=='C' else f'b2_states/b15_b2_{arm}_rk8_kahan_{n}.npz')
                prev=base/'stage-14'/old/'data'/(f'{arm}_{n}.npz' if team=='C' else f'b_states/b14_{arm}_rk8_kahan_{n}.npz')
                with np.load(file,allow_pickle=False) as z,np.load(prev,allow_pickle=False) as x:
                    if team=='C':
                        state=z['state'][0];check=x['state'][-1,:,0];assert z['start']==1500 and z['n']==n
                    else:
                        state=z['planet_edges'][0];check=x['planet_edges'][-1];assert z['n_steps_seg']==n
                b=state.tobytes()
                assert state.shape==(4,) and state.dtype==np.dtype('<f8') and b==check.tobytes() and np.isfinite(state).all()
                w.writerow([group+'-'+team+str(n//1000),group,team,n,len(buf),*[float(x).hex()for x in state],digest(b),str(file.relative_to(base)),digest(file.read_bytes())])
                buf.extend(b)
    assert len(buf)==256 and len(set(bytes(buf[i:i+32])for i in range(0,len(buf),32)))==8
    return {'states.bin':bytes(buf),'handoff.csv':table.getvalue().encode()}
if __name__=='__main__':
    for file,b in extract().items():
        assert (Path(__file__).parent/file).read_bytes()==b
        print(file,len(b),digest(b))
