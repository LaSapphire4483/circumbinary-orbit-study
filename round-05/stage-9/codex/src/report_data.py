from score import *
def field_check(p):
    res=[]
    for tag,e,h in [('max_saved',p.loc[p.e.idxmax(),'e'],p.loc[p.e.idxmax(),'alpha']),
                ('peak_dense_at_upper_alpha',p.e_dense.max(),.21),('domain_corner',.44,.21)]:
        for k in (10,11,12):
            amp=series(e,h,k);a256,d256=harmonics(e,h,k,256);a512,d512=harmonics(e,h,k,512)
            res.append(dict(test=tag,k=k,e=e,alpha=h,series20=amp,integral20=a512[-1],
                 direct=d512,abs_grid=abs(d512-d256),rel_series=abs(amp/a512[-1]-1),
                 rel_direct=abs(amp/d512-1),residual_after_removal=d512-amp))
    v=pd.DataFrame(res)
    print('Projection stress tests',v[['rel_series','rel_direct','abs_grid']].max().to_dict())
    v.to_csv('part2/projection.csv',index=False)
def main():
    lib=getlib(); rows=[];width=[];raw=[];peak=[]
    for s in sorted(STARTS):
        for n in STEPS:
            row,w,obs,p=load('part2/s%d_%d.npz'%(s,n),lib)
            rows+=row;width+=w;raw+=obs;peak+=p
    x=pd.DataFrame(rows);w=pd.DataFrame(width);p=pd.DataFrame(peak);d=pd.DataFrame(raw)
    delays,effects=contrasts(x)
    for name,tbl in [('events',x),('pairs',delays),('interaction',effects),('width',w),('peaks',p)]:tbl.to_csv(f'part2/{name}.csv',index=False)
    d.to_csv('part2/trajectory.csv.gz',index=False,float_format='%.12g',compression={'method':'gzip','mtime':0})
    field_check(p)
    assert len(x)==64 and x.status.eq('ok').all()
    assert (x[['dE','dL']].values<1e-8).all() and x.maxjump.max()<np.pi/2
    print('branches, recorded first losses and guards',len(x),sum(x.hit>=0),sum(x.fail>0))
    print('failures',x[x.fail>0][['start','n','arm','stop','fail','guard_step','hit']].to_string(index=False))
    print('velocity event differences',sum(x.hit!=x.vhit),'max velocity change',x.max_dv.max())
    print('max conservation and angle jumps',x[['dE','dL','maxjump']].max().to_dict())
    print('baselines',x[x.arm=='B'][['start','n','hit','ref_shift','by1385']].round(1).to_string(index=False))
    print('edge delays',delays[delays['mode']=='raw'].pivot(index=['start','n'],columns='arm',values='years').round(2).to_string())
    print('bound types',delays[delays['mode']=='raw'].pivot(index=['start','n'],columns='arm',values='kind').to_string())
    print('factorial',effects[effects['mode']=='raw'][['start','n','protocol','censored','gain_on','gain_off','restricted','kind']].round(1).to_string(index=False))
    matches=[]
    for n in STEPS:
        f=np.load(f'part2/s1381_{n}.npz')
        first=np.load('part1/p9_last_32000.npz')
        for u,v,label in ((3,3,'B'),(4,6,'N'),(5,5,'T')):
            diff=abs(f['states'][:5,[0,1,2,u]]-first['states'][:,[0,1,2,v]])
            matches.append(dict(n=n,arm=label,max_position=diff[:,:,:2].max(),max_momentum=diff[:,:,2:].max()))
    g=pd.DataFrame(matches);g.to_csv('part2/matched.csv',index=False)
    print('first 4 segment repeat errors',g.to_string(index=False))
    assert g[g.n==32000].max_position.max()==0.
    print('early vs late reversal check')
    for lab in ('N','Nr','S'):
        vals=delays[delays.arm==lab].pivot(index=['start','n'],columns='mode',values='sign')
        print(lab,vals.to_string())
if __name__=='__main__':main()
