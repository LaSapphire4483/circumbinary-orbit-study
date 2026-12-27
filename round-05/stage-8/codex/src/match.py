"""Match shared endpoints and the unmodified massive histories across previous and current maps."""
from core import *
rows=[]
for ph in (1,6):
    for n in (32000,64000):
        a=np.load(f'check/stage7/p{ph:02d}_start_{n}.npz')
        b=np.load(f'part2/p{ph}_{n}.npz')
        assert int(a['start'])==int(b['first'])==1230 and int(a['n'])==int(b['n'])==n
        assert not np.any(b['failed'][[0,8]])
        for name,i,j in [('massive',slice(None,3),slice(None,3)),('full',3,11),('removed',5,3)]:
            x,y=a['states'][:,i],b['states'][:,j]
            rows.append(dict(ph=ph,n=n,arm=name,exact=np.array_equal(x,y),max_abs=np.max(abs(x-y))))
z=pd.DataFrame(rows);z.to_csv('check/match.csv',index=False)
print('Stage 7 matched histories',z.exact.sum(),'of',len(z),'largest difference',z.max_abs.max())
assert z.exact.all()
