from core import *
spec=[[0,0,0,20],[0,.5,0,20],[1,0,0,20],[1,.5,0,20]]
file='check/neighbor.npz'
if '--run' in sys.argv:
    assert not Path(file).exists()
    integrate((9,1230,1500,128000,4,spec,file,time.monotonic()+230))
a=pd.DataFrame(score(file));a.to_csv('check/neighbor.csv',index=False)
print(a[['slot','w11','w10','raw','smooth','stop','fail','dE']].to_string(index=False))
for name in ['raw','smooth']:
    times=a[name].to_numpy()
    cut=a.cut.min()-(0 if name=='raw' else .5*H)
    known=times<=cut
    v=np.where(known,times,cut)
    coeff=np.array([1,-1,-1,1])
    kind={frozenset():'observed',frozenset({1}):'lower',frozenset({-1}):'upper',frozenset({-1,1}):'unbounded'}[frozenset(coeff[~known])]
    print(name,'restricted gains',v[1]-v[0],v[3]-v[2],'interaction',v@coeff,'uncapped status',kind)
