"""End segment of every path, longer replay for the historically ill-conditioned cells."""
from inputs18 import *
from multiprocessing import get_context
def integrate(job):
    side,j,start=job;r=plan.iloc[j]
    x,y=raw(side,r)
    a,b=run(side,'Y',r.n,1720+start,20-start,256,x[start].copy())
    return dict(team=side,id=r.id,start=1720+start,segments=20-start,steps=r.n*(20-start),edges_exact=equal(x[start:],a),samples_exact=equal(y[start:],b),max_abs=abs(y[start:]-b).max())
if __name__=='__main__':
    tests=[]
    for side in 'CN':
        for j,r in plan.iterrows():
            start=0 if r.seed=='N96' and r.direction=='direct' and r.power==7 else 19 
            tests.append((side,j,start))
    # Interleave teams and distribute the longest checks first.
    tests.sort(key=lambda x:(x[2],x[1],x[0]))
    data=[]
    with get_context('fork').Pool(4) as pool:
        for res in pool.imap_unordered(integrate,tests,chunksize=1):
            data.append(res)
            if len(data)%40==0:print('Checked',len(data),'paths',flush=True)
    f=write('replays',sorted(data,key=lambda r:(r['id'],r['team'])))
    print(f.groupby('team').agg({'steps':'sum','segments':'sum','edges_exact':'sum','samples_exact':'sum','max_abs':'max'}))
