"""Optional exact check against the frozen Stage 9 arrays. Pass path to round-05/stage-9/codex."""
from integrate import *
def compare(prev):
    rows=[]
    for start in (1360,1300):
        for n in (32000,64000):
            old=np.load(prev/'part2'/f's{start}_{n}.npz')
            for a,g in [('base','B'),('full','Nr')]+([('step0','N')] if start==1300 else []):
                q=np.load(path(start,n,a))['states']
                j=old['arms'].tolist().index(g)
                p=old['states'][:,[0,1,2,j+3]]
                assert p.shape==q.shape
                rows.append(dict(start=start,n=n,arm=a,edges=len(q),max_abs_state_gap=abs(p-q).max(),
                        identical=bool(np.array_equal(p,q))))
    x=pd.DataFrame(rows)
    print(x.to_string(index=False))
    x.to_csv('notes/previous.csv',index=False)
if __name__=='__main__':compare(Path(sys.argv[1]))
