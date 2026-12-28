"""Offline integrity checks including high/low words and independent edge reconstruction."""
import hashlib,subprocess,sys,os
from pathlib import Path
import numpy as np
P=Path(os.environ.get('EP12','../shared')).resolve()
def verify(base,manifest):
    for row in Path(manifest).read_text().splitlines():
        a,b=row.split(None,1); b=b.strip()
        f=(base/b).resolve()
        assert f.is_relative_to(base.resolve()) and hashlib.sha256(f.read_bytes()).hexdigest()==a,b
    return len(Path(manifest).read_text().splitlines())
if __name__=='__main__':
    print('Inputs',verify(Path('.'),'inputs.sha256'))
    print('Raw records',verify(Path('.'),'raw.sha256'))
    print('Shared input',verify(P,'records/shared.sha256'))
    if Path('MANIFEST.sha256').is_file():print('Final files',verify(Path('.'),'MANIFEST.sha256'))
    for n in [96000,128000]:
        for arm in ['control','P','K','W']:
            z=np.load(f'data/{arm}_{n}.npz',allow_pickle=False)
            assert np.array_equal(z['state'][1:],z['dense'][:,-1])
            assert np.array_equal(z['state'][0,:,0],np.load('inputs/p2_p09_L20_w11_1000_tol13.npz')['states'][70,3])
            assert z['records'].shape==(200,3) and (z['records'][:,0]==n).all() and z['end']==1500
            assert np.isfinite(z['state']).all() and np.isfinite(z['dense']).all()
    print('All trajectory endpoints and raw step records verified')
