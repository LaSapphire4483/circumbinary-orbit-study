"""Replay all checkpoint intervals, verify exact cell coefficients, optionally cache on local disk."""
import hashlib,sys,ctypes as ct,subprocess,tempfile,argparse
from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
def build(temp,fine=False):
    name=Path(temp).resolve()/('test.so' if fine else 'primary.so')
    opts=['-DORDER=28','-DCELLS=15360'] if fine else []
    subprocess.run(['sh','compile.sh','-fPIC','-shared',*opts,'ephem.c','sample.c','-o',name],cwd=here,check=True)
    lib=ct.CDLL(str(name))
    v=ct.c_void_p
    lib.ep_expand.argtypes=[v,v,v]
    lib.ep_expand.restype=None
    for f in [lib.ep_at,lib.ep_at_ld]:
        f.argtypes=[v,ct.c_int,ct.c_double,ct.c_int,v]; f.restype=None
    lib.ep_build.restype=None
    lib.ep_build()
    return lib
def anchor(fine=False):
    q=np.fromfile(here/('finer.bin' if fine else 'anchors.bin'),dtype='<f8').reshape(-1,3,4,2)
    assert q.shape==(13001,3,4,2) and np.isfinite(q).all() and sys.byteorder=='little'
    return q
def replay(lib,ar,k):
    out=np.empty((3,4,2),np.float64)
    buf=np.empty(lib.ep_size(),np.uint8)
    lib.ep_expand(ar[65*k].ctypes.data,buf.ctypes.data,out.ctypes.data)
    assert out.tobytes()==ar[65*(k+1)].tobytes()
    return buf
def main():
    flags=argparse.ArgumentParser()
    flags.add_argument('--cache',type=Path)
    flags.add_argument('--make-hashes',action='store_true')
    args=flags.parse_args()
    if args.cache:args.cache.mkdir(exist_ok=True,parents=True)
    hashes=here/'cells.sha256'
    if args.make_hashes:assert not hashes.exists()
    else:expected=hashes.read_text().splitlines();assert len(expected)==200
    rows=[]
    with tempfile.TemporaryDirectory() as path:
        so=build(path);ar=anchor()
        for k in range(200):
            buf=replay(so,ar,k)
            name=f'{k+1300}.cells'
            row=hashlib.sha256(buf).hexdigest()+'  '+name
            if not args.make_hashes:assert row==expected[k],row
            rows.append(row)
            if args.cache:
                f=args.cache/name
                if f.exists():assert hashlib.sha256(f.read_bytes()).hexdigest()==row[:64]
                else:
                    with f.open('xb') as fp:fp.write(buf)
            if k%25==24:print(k+1,'segments checked',flush=True)
    if args.make_hashes:hashes.write_text('\n'.join(rows)+'\n')
if __name__=='__main__':main()
