from core import *
levels=[6,8,10,20];steps=[256000,128000,64000,32000]
spec=[[0,1,0,L] for L in levels]
if __name__=='__main__':
    start=time.monotonic()
    jobs=[(6,1451,1467,n,4,spec,f'part1/order_{n}.npz',start+115) for n in steps]
    if '--run' in sys.argv:
        with get_context('fork').Pool(4) as pool:pool.map(integrate,jobs,chunksize=1)
    a=pd.DataFrame([r for x in jobs for r in score(x[6])])
    old=pd.read_csv('inputs/reference_edges.csv')
    a=a.merge(old[['L','n','edge','hann']],on=['L','n'],suffixes=('','_s7'),validate='one_to_one')
    a['shift']=a.edge-a.edge_s7;a.to_csv('part1/timing.csv',index=False)
    print(a.pivot(index='L',columns='n',values='edge'))
    print('max',a[['dE','dL','residual','e_peak']].max().to_dict())
    print('max edge, Hann differences',abs(a['shift']).max(),abs(a.smooth-a.hann).max())
    assert (a.fail==0).all() and (a.status=='ok').all() and (a.side==1).all() and (a.stop==1467).all()
    assert (abs(a['shift'])<=1).all() and np.all(abs(a[a.L==6].edge.values-a[a.L==20].edge.values-4)<=1)
