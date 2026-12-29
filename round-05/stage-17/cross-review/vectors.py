"""Post-seal. Keep complete vector contributions and both paths on every edge."""
from factorial import *
sq=read('squares.csv');rows=[];summ=[];meta=[]
for seed,epoch in product(seeds,epochs):
    m={}
    for h,s,n in product('CN','CN',grids):
        with load(L/f'{s}{seed}_{epoch}_{h}_base_{n}.npz')as z:m[h,s,n]=z['p'][::256]
    for kind,fix in [('source_solver',96000),('source_solver',128000),('source_grid','C'),('source_grid','N'),('solver_grid','C'),('solver_grid','N')]:
        k={'source_solver':[(i,j,fix)for i,j in product('CN','CN')],'source_grid':[(i,fix,j)for i,j in product('CN',grids)],'solver_grid':[(fix,i,j)for i,j in product('CN',grids)]}[kind]
        a,b,c,d=[m[j]for j in k];t=np.arange(epoch,1901);z=dict(seed=seed,epoch=epoch,kind=kind,fix=fix)
        block=dict(ac=(a-c)/scale,cd=(c-d)/scale,ab=(a-b)/scale,bd=(b-d)/scale,ad=(a-d)/scale,I=((a-b)-(c-d))/scale)
        item={**z,'t':t}
        for name,diff in block.items():
            for j,field in enumerate(['x','y','px','py']):item[name+'_'+field]=diff[:,j]
            item[name]=norm(diff)
        for batch,(l,r)in enumerate([('ac','cd'),('ab','bd')]):
            assert max(norm(block[l]+block[r]-block['ad']))<2.e-14
            item['cancel'+str(batch+1)]=np.maximum(0,item[l]+item[r]-item['ad'])
        zz=pd.DataFrame(item);rows.append(zz)
        q0=sq[(sq.seed==seed)&(sq.epoch==epoch)&(sq.kind==kind)&(sq.fix==str(fix))]
        assert max(abs(q0.I_state.values-item['I']))<1e-13
        for w,lo,hi in slices(epoch):
            sub=zz[zz.t.between(lo,hi)]
            for k0 in list(block)+['cancel1','cancel2']:
                y=sub[k0].to_numpy()
                summ.append(dict(**z,window=w,start=lo,end=hi,term=k0,peak=max(y),at=int(sub.t.iloc[y.argmax()]),rms=rms(y),final=y[-1]))
write('vectors',pd.concat(rows,ignore_index=True))
write('vector_summary',summ)
x=read('contrasts.csv')
z=x.query('effect=="source" and epoch==1720 and seed=="C128" and window=="full"')
print(z[['fixed','other','over1','over5','over10','over30','over90','can','can256','da','devec','ml']].to_string(index=False))
y=read('contrasts_by_edge.csv')
print(y.query('seed=="C128" and effect=="source" and epoch==1720 and other=="128000" and t==1884').to_string(index=False))
print(x.query('window=="first20" and effect=="solver"').groupby(['epoch','seed']).agg({'can':'max','d_peak':'max'}))
print('Program only peak gaps among two restarts over common interval')
print(x.query('window=="common" and effect=="solver"').groupby(['epoch','seed']).agg({'can':'max','d_peak':'max'}))
turns=[]
nt=read(N17/'data/b1_dense_diagnostics.csv')
for (seed,epoch,src,n),r in mainrows():
    for team in 'CN':
        with load(L/(team+r['id']+'.npz'))as z:
            for tag,k in product(('can','vel'),(64,256)):
                vals=z[tag][::256//k]
                span=np.ptp(vals)/360;net=(vals[-1]-vals[0])/360
                if team=='N':
                    v=nt[(nt.job_id==r['id'])&(nt.obs.str.startswith(tag))&(nt.samples_per_seg==k)]
                    assert len(v)==1 and max(abs(v.iloc[0].net_turns-net),abs(v.iloc[0].span_turns-span))<1e-9
                turns.append(dict(team=team,id=r['id'],obs=tag,samples=k,net_turns=net,span_turns=span))
print(write('turns',turns).groupby('obs').agg({'net_turns':['min','max'],'span_turns':'max'}))
print(x.query('window=="full" and effect=="source"').groupby('seed')[['over1','over5','over10','over30','over90']].agg(['min','max']).to_string())
