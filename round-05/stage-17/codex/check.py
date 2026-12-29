from probes import *
import itertools
from pathlib import Path
t=Path(os.environ['T'])
def previous(seed):
    return load(t/'codex/data'/f'Y_{seed}_128000.npz')
def pilot(i):
    s=library();g=grid(i)
    x=np.fromfile('inputs/starts.bin','<f8').reshape(2,4,4)[int(i==1800)].copy()
    y=x.copy();samples,record=segment(s,g,128000,'Y',y)
    for j,label in [(0,'C128'),(2,'N96')]:
        with previous(label) as f:
            k=i-1500
            assert f['state'][k].tobytes()==x[j].tobytes()
            assert f['dense'][k].tobytes()==samples[:,j].tobytes()
            assert f['stats'][k].tobytes()==record[j].tobytes()
            assert f['state'][k+1].tobytes()==y[j].tobytes()
    solo,r=segment(s,g,128000,'Y',x[1:2].copy())
    assert solo[:,0].tobytes()==samples[:,1].tobytes() and r[0].tobytes()==record[1].tobytes()
    print('Native C128 & N96, scalar validation passed',i,flush=True)
if __name__=='__main__':
    assert set(hashes)==set(range(1300,1900))
    print(platform.platform(),sys.version,np.__version__,scipy.__version__,flush=True)
    build()
    print('DOP853 tableau',digest(a.tobytes()+b.tobytes()+c.tobytes()),'build',digest(Path('src/lanes.so').read_bytes()),flush=True)
    with mp.get_context('fork').Pool(3) as pool:
        z=pool.map_async(pilot,[1720,1800]);probes()
        for i in sorted(hashes):grid(i)
        print('Checked 200 original + 400 extension blocks and joins',flush=True);z.get()
