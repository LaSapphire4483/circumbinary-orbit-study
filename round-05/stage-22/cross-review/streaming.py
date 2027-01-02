"""Fetch immutable public Stage 22 scientific arrays in bounded batches. Keep bytes in memory only."""
from inventory import *
import tempfile, numpy as np
def stream():
    db=ls(NR,N0,nbase)
    signed=manifests(N/'seal_final.txt')
    assert len(db)==149
    names=sorted(k for k in db if k.startswith(nbase+'data/runs/'))
    assert len(names)==72
    url=git(R,'remote','get-url','origin').decode().strip()
    idx={r['run']:r for r in csv.DictReader((N/'data/b_runlog.csv').open())}
    inv=list(csv.DictReader(open('static.csv')))
    data={}
    for l in range(0,len(names),10):
        group=names[l:l+10]
        with tempfile.TemporaryDirectory(dir=W)as q:
            git(q,'init','--bare','-q')
            git(q,'remote','add','origin',url)
            ids='\n'.join(db[k] for k in group)+'\n'
            sp.run(['git','-C',q,'-c','fetch.unpackLimit=1','fetch','-q','--no-tags','--no-write-fetch-head','--no-auto-maintenance','origin','--stdin'],input=ids.encode(),check=True)
            for f in group:
                h=db[f];key=Path(f).stem
                b=git(q,'cat-file','blob',h);assert_blob(b,h)
                assert sha(b)==signed[f]==idx[key]['npz_sha256']
                inv.append(dict(team='N',path=f,size=len(b),blob=h,sha=sha(b)))
                data[key]=b
        print('Verified batch',len(data),flush=True)
    assert {s['path'] for s in inv if s['team']=='N'}==set(db)
    put('inventory',inv)
    return data
if __name__=='__main__':
    data=stream()
    with np.load(io.BytesIO(data[sorted(data)[0]]),allow_pickle=False) as d:print({a:d[a].shape for a in d.files})
