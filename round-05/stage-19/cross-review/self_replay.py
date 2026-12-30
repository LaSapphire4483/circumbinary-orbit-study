"""Post-seal read-only native reproduction of all 16 Codex runs."""
from support import *
import concurrent.futures as cf
def run(key):
    j,n,model=key
    with np.load(CO/'raw'/(tags[key]+'.npz'))as z:
        p=initial(j);s,e,stats=z['samples'],z['extra'],z['stats']
        changes=0;absmax=0.;steps=0
        for i in range(20):
            m=6400 if model=='Y' and j>=2 and i in (9,10) else 256
            x,t=segment(p,grid(i+1720),n,model,i+1720,m)
            steps+=int(t[4])
            for a,b in [(x[m//256-1::m//256],s[i]),(t[:5],stats[i,:5])]+([(x,e[i-9])]if m==6400 else []):
                changes+=np.count_nonzero(a.view('u8')!=b.view('u8'))
                absmax=max(absmax,np.max(np.abs(a-b)))
        return dict(name=tags[key],steps=steps,changed=changes,maxabs=absmax)
if __name__=='__main__':
    with cf.ThreadPoolExecutor(max_workers=3)as pool,open('self_replay.csv','w')as f:
        for i,r in enumerate(pool.map(run,tags)):
            if not i:w=csv.DictWriter(f,r.keys());w.writeheader()
            w.writerow(r);f.flush()
