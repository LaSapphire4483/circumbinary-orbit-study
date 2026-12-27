"""Before replay, validate continuation prefixes and input ties on the original files."""
import numpy as np
from pathlib import Path
import hashlib,sys
from run import archive,labels
def check():
    listed=0
    for path in sorted(Path('part2/partial').glob('s*.npz')):
        with np.load(path) as original,np.load(Path('part2')/path.name) as resumed:
            assert str(original['status'])=='timeout'
            assert str(resumed['status'])=='ok'
            assert int(resumed['start'])==int(original['start'])
            assert int(resumed['n'])==int(original['n'])
            assert int(resumed['sub'])==int(original['sub'])==16000
            assert str(resumed['arms'])==str(original['arms'])
            for key in ['stats','states','trans','con']:
                v=original[key];k=len(v)
                assert not k or np.array_equal(resumed[key][:k],v,equal_nan=True),key
            print(path.name,len(original['states'])-1,'prefix preserved')
            listed+=1
    assert listed==6
    for path in sorted(Path('part2').glob('s*.npz')):
        with np.load(path) as a:
            s=int(a['start']);n=1500-s
            root=archive(9)[s]
            assert len(a['states'])==n+1 and len(a['stats'])==n and len(a['con'])==n and len(a['trans'])==n
            assert a['arms'].tolist()==labels
            assert np.array_equal(a['states'][0,:3],root[:3]) and np.all(a['states'][0,3:]==root[3])
            for j,last in enumerate(a['last']):
                assert np.isfinite(a['stats'][:last-s,j]).all()
                if last<1500:assert np.isnan(a['stats'][last-s:,j]).all()
    print('schedule, lengths, validity masks and full initial states OK')
if __name__=='__main__':check()
