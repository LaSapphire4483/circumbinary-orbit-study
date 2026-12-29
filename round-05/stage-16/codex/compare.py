from pathlib import Path
import numpy as np
for dest,source,spec,count in [('data','reference','*.npz',16),('supplement','reference_pairs','pair_*.npz',8)]:
    paths=sorted(Path(source).glob(spec))
    assert len(paths)==count
    for p in paths:
        with np.load(p,allow_pickle=False)as a,np.load(Path(dest)/p.name,allow_pickle=False)as b:
            assert sorted(a.files)==sorted(b.files)
            for name in a.files:
                x=a[name];y=b[name]
                assert x.dtype==y.dtype and x.shape==y.shape and x.tobytes()==y.tobytes(),(p,name)
    print(dest,'exact arrays',count)
