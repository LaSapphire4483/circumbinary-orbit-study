from run import *
from projection import series
z=np.load('part2/s1230_64000.npz')
s=1230;n=64000;lib=getlib()
p=z['states'][1441-s].copy()
assert z['last'].min()==1443
bad=np.zeros(8,np.int32);when=bad.copy();buf=np.full((n+3,11,4),np.nan)
rows=[]
for edge in [1441,1442]:
    buf[:]=np.nan;out=buf[1:-1]
    kick(p,H);out[0]=p
    rc=lib.solve(p,n,H/n,C12,B12,dc.C[:12].copy(),out[1:],bad,when,edge-s,omegaH,n)
    assert not rc and not bad.any() and np.isnan(buf[[0,-1]]).all() and np.isfinite(out).all()
    kick(p,H);assert np.array_equal(p,z['states'][edge+1-s])
    q=out[1:,[0,1,2,3+6]]
    e,a=measures(q);e=abs(e[:,0]);a=a[:,0]
    d=np.linalg.norm(q[:,1,:2]-q[:,0,:2],axis=1)
    gaps=[abs(a-d*(k/2)**(2/3))/(a*np.sqrt((16./3)*w*abs(series(e,d/(2*a),k)))) for k,w in [(11,.5),(12,1.)]]
    joint=np.maximum(*gaps)<1
    assert joint[3::4].sum()==z['stats'][edge-s,6,19]
    for i in np.where(joint)[0]:
        rows.append(dict(start_edge=edge,step=i+1,t=(edge+(i+1)/n)*H,original_sample=(i+1)%4==0,
                   sma=a[i],ecc=e[i],gap11=gaps[0][i],gap12=gaps[1][i]))
a=pd.DataFrame(rows);a.to_csv('part2/tail.csv',index=False)
print(a.groupby('start_edge').agg({'original_sample':'sum','step':'count','t':['min','max']}).to_string())
