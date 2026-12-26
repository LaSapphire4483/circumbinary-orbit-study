"""Generate a continuation that leaves every complete primary boundary intact."""
from pathlib import Path
a=Path('src/run.py').read_text().replace('src/stage.so','extra/extended.so')
a=a.replace("outname=Path('results')","outname=Path('extra')/('cadence' if stride==8 else 'completion')")
a=a.replace('    for i in range(start,stop):','''    first=start
    if stride==4:
        z=np.load('results/'+outname.name)
        history=list(z['states']);rows=list(z['measure'])
        p=history[-1].copy();err=z['err'].copy()
        first=start+len(rows)
    for i in range(first,stop):''')
a=a.replace('limit=time.time()+479','limit=time.time()+238').replace("jobs=[(f,n,4,limit) for f","jobs=[(f,n,s,limit) for s in [4,8] for f")
Path('extra/continue.py').write_text(a)
s=Path('src/score.py').read_text().replace("from run import *","import sys;sys.path.insert(0,'src')\nfrom run import *").replace("Path('results')","Path(sys.argv[1])").replace("'results/","sys.argv[1]+'/")
Path('extra/summarize.py').write_text(s)
