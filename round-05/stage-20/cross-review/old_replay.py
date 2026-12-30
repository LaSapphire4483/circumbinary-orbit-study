"""Fresh S19 Y runs for N96 using the prior archived wrapper and kernel."""
import os,sys,csv,concurrent.futures as cf,subprocess as sp
from pathlib import Path
u=Path(os.environ['U'])
os.environ['N']=str(u/'neon')
sys.path.insert(0,str(u/'cross-review'))
sp.run(['bash',str(u/'cross-review/native.sh')],check=True)
import replay
jobs=[p for p in replay.new if p.name.startswith('Y_N96_')]
assert len(jobs)==4
with cf.ThreadPoolExecutor(max_workers=4)as pool:rows=list(pool.map(replay.run,jobs))
with open('old_replay.csv','w')as f:
 w=csv.DictWriter(f,rows[0]);w.writeheader();w.writerows(rows)
print(rows);assert all(not x['changed']for x in rows)
