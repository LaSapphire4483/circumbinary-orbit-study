"""Continue both published double-double ephemerides, without advancing a planet."""
from pathlib import Path
import sys,hashlib,ctypes as ct,numpy as np,tempfile,argparse,subprocess
here=Path(__file__).resolve().parent
old=here.parents[1]/'stage-12/shared'
sys.path.insert(0,str(old))
import expand as base
from expand import build,replay
START=1500
COUNT=400
def anchor(fine=False):
    q=np.fromfile(here/('finer.bin' if fine else 'anchors.bin'),dtype='<f8').reshape(-1,3,4,2)
    assert q.shape==(65*COUNT+1,3,4,2) and np.isfinite(q).all() and sys.byteorder=='little'
    assert q[0].tobytes()==base.anchor(fine)[-1].tobytes()
    return q
def keep(p,b):
    if p.exists():
        assert p.read_bytes()==b,str(p)
    else:
        with p.open('xb') as f:f.write(b)
def main():
    cmd=argparse.ArgumentParser()
    cmd.add_argument('--cache',type=Path)
    cmd.add_argument('--generate',choices=['main','fine'])
    cmd.add_argument('--output',type=Path)
    args=cmd.parse_args()
    assert bool(args.generate)==bool(args.output)
    subprocess.run(['sha256sum','--quiet','-c','MANIFEST.sha256'],cwd=old,check=True)
    target=args.output if args.output else here
    if args.cache:args.cache.mkdir(exist_ok=True,parents=True)
    target.mkdir(exist_ok=True,parents=True)
    fine=args.generate=='fine'
    with tempfile.TemporaryDirectory() as work:
        so=build(work,fine)
        rows=[]
        if args.generate:
            so.ep_next.argtypes=[ct.c_void_p]*4;so.ep_next.restype=None
            ar=np.empty((65*COUNT+1,3,4,2),np.float64)
            ar[0]=base.anchor(fine)[-1]
            buf=np.empty(so.ep_size(),dtype='u1')
        else:
            ar=anchor();expected=(here/'cells.sha256').read_text().splitlines();assert len(expected)==COUNT
        for j in range(COUNT):
            if args.generate:
                initial=ar[j*65].copy()
                so.ep_next(initial.ctypes.data,ar[j*65].ctypes.data,buf.ctypes.data,ar[j*65+65].ctypes.data)
                assert ar[j*65].tobytes()==initial.tobytes() and np.isfinite(ar[j*65:j*65+66]).all()
            else:buf=replay(so,ar,j)
            if not fine:
                name=f'{START+j}.cells'
                row=hashlib.sha256(buf).hexdigest()+'  '+name
                if not args.generate:assert row==expected[j]
                rows.append(row)
                if args.cache:keep(args.cache/name,buf.tobytes())
            if j%25==24:print(j+1,'segments',flush=True)
        if args.generate:
            keep(target/('finer.bin' if fine else 'anchors.bin'),ar.tobytes())
            if not fine:keep(target/'cells.sha256',('\n'.join(rows)+'\n').encode())
if __name__=='__main__':main()
