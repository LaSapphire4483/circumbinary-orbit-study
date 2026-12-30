"""Tally common and distinct pre-registered tests without counting grids as independent cases."""
from support import *
m=read('B_geometry.csv');u=read('B_splits.csv');d=read('B_intervention.csv')
c=read('B_matches.csv')
f=read('B_dips.csv');t=read('B_timing.csv');v=read('B_decomp.csv')
res=[]
def record(test,window,model,obj,cut,how,scope='joint'):
    for j,p in obj.groupby('center'):
        z=p['value'].to_numpy()
        votes=cut(z);yes=votes.sum()
        assert len(z)==(1 if model=='K' else 4) and np.isfinite(z).all()
        res.append(dict(test=test,phase=window,model=model,**meta(j),minimum=z.min(),maximum=z.max(),scope=scope,rule=how,n=len(z),status='yes' if yes==len(z) else 'no' if yes==0 else 'split'))
def test(label,window,model,o,field,cut,rule,scope='joint'):
    record(label,window,model,o.assign(value=field),cut,rule,scope)
for tag,model in product(('1730','1740','late','all'),['Y','Yminus10','K']):
    b=m[(m.model==model)&(m.window==tag)]
    assert b.quality.all()
    test('near',tag,model,b,b.rho,lambda x:x<=.02,'rho<=.02')
    test('phase',tag,model,b,np.minimum(b.phase_T,b.phase_N),lambda x:x>=.9,'min projection>=.9')
    test('length',tag,model,b,b.length_share,lambda x:x>=.9,'share>=.9','Codex')
    test('thin',tag,model,b,b.sv_ratio,lambda x:x<=.01,'small/large<=.01','Codex')
    test('dominant',tag,model,b,1/b.sv_ratio,lambda x:x>=10,'large/small>=10','Neon')
    for q in ('flip','turn'):
        test(q,tag,model,b,b['G_'+q]/b.G,lambda x:x>=2,'G control / direct>=2','Codex')
    if model=='Y':
        l=d[d.window==tag]
        test('switch',tag,'paired',l,l.G_ratio,lambda x:(x>=2)|(x<=.5),'G off / Y >=2 or <=.5')
        test('loss',tag,'paired',l,l.loss.astype(int),lambda x:x==1,'Y near and off outside')
for model in models:
    b=u[u.model==model]
    test('transfer','late',model,b,b.fit,lambda x:x<=.05,'R(c*)/R(0)<=.05')
    test('weight5','early',model,b,abs(b.early_c0-1),lambda x:x<=.05,'early relative to c0 within 5%','Codex')
    test('weight25','early',model,b,b.early_c0,lambda x:(x>=.8)&(x<=1.25),'early / c0 in [0.8,1.25]','Neon')
    if model=='Yminus10':
        test('cross05','late',model,b,b.Y_weight,lambda x:x<=.05,'R(c* Y)/R(0)<=.05','Codex')
        test('cross10','late',model,b,b.Y_weight,lambda x:x<=.10,'R(c* Y)/R(0)<=.10','Neon')
        test('early_weights','early',model,b,b.early_Y_ratio,lambda x:(x>=.8)&(x<=1.25),'early off / early Y in [0.8,1.25]','Neon')
b=f[f.cadence==6400]
test('timing','dip','Y',b,abs(b.minimum-1730.),lambda x:x<=.25,'abs(time-1730)<=.25','Codex')
test('deep','dip','Y',b,b.Gmin,lambda x:x<.01,'Gmin<.01','Codex')
z=save('votes',res);assert not (z.status=='split').any()
print('distinct rule tallies',len(z))
print('paired maximum',c.groupby('window').max(numeric_only=True).loc[['1730','1740','late','all'],['col_rel','M_rel','drho']])
print('all grids valid',c[['near_consensus','phase_consensus','numerical']].sum())
print('A 1730')
print(v.query("center==2 and window=='1730' and n==128000")[['team','power','G','fd','gap','Mreal','Ecol']].to_string(index=False))
for model in models:
    for window in ['late','1740']:
        b=m[(m.model==model)&(m.window==window)]
        print(model,window,b.groupby('seed').rho.agg(['min','max']).to_string(),'min phase',min(b.phase_T.min(),b.phase_N.min()))
print('weights',u.query('model=="Yminus10"').groupby('center')[['early_Y_ratio','fit','Y_weight']].mean())
print('N96 t=1730 vs trough')
print((1730-1729.981875)*H*365.25,(1729.981875-1729.2653125)*H,(1729.2653125-1729.258125)*H*365.25,(1729.2653125-1729.25796875)*H*365.25)
b=m[m.team=='N'].copy();a=d[(d.window=='1740')&(d.team=='N')].copy()
n=read(ND/'b3_y_vs_y10_paired.csv')
net=b[b.window=='1740'].pivot(index=['center','n'],columns='model',values='net')
rat=net.Yminus10/net.Y
x=a.set_index(['center','n']).G_ratio.to_frame('from_xi');x['from_net']=rat;x['reported']=n.set_index(['center','n']).G_direct_Y10_over_Y
x['absolute']=abs(x.from_xi-x.from_net);assert np.allclose(x.reported,x.from_net,rtol=1e-12,atol=1e-14)
x.to_csv('gain_definition.csv');print('nominal G ratio vs net vector',x.absolute.max())
print('N,Y endpoint largest relative delta')
for hist in (2,3):
 z=v.query("team=='N' and center==@hist and window=='1740'");print(hist,abs(z.fd/z.G-1).max())
print('N 1730 ratio',a.shape)
