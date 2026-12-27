from core import *
from projection import series
a=pd.read_csv('part2/events.csv',float_precision='round_trip')
amp=[];ecc=[];ret=[];intr=[]
for file in sorted(Path('part2').glob('p[169]_*.npz')):
    z=np.load(file)
    ph=int(z['phase']);n=int(z['n'])
    sub=a[(a.phase==ph)&(a.n==n)].set_index('slot')
    base=sub.loc[8];q=z['states'];k=int(z['first'])
    stop=int(base.edge if base.edge>0 else base.stop+1)
    x=q[:stop-k,[0,1,2,11]]
    e0,as0=measures(x);h=np.linalg.norm(x[:,1,:2]-x[:,0,:2],axis=1)/as0[:,0]/2
    e=abs(e0[:,0]);A=[series(e,h,m) for m in [10,11,12]]
    for i in range(len(x)):
        amp.append(dict(phase=ph,n=n,edge=k+i,e=e[i],alpha=h[i],k10=A[0][i],k11=A[1][i],k12=A[2][i],ten=A[0][i]/A[1][i],twelve=A[2][i]/A[1][i]))
    past=history(ph,k)[:k]
    for j,r in sub.iterrows():
        sel=q[:int(r.stop)-k+1,[0,1,2,3+j]]
        edges=np.concatenate([past,sel])
        vec=measures(edges)[0][:,0]
        theta=np.unwrap(np.angle(vec*vec))
        t=np.arange(len(theta))*H;d=np.degrees(theta-np.median(theta[(t>=6000)&(t<=12000)]))
        hit=int(r.edge)
        if hit>=0:
            ext=abs(d[hit:])>180
            returns=sum(~ext);assert returns==r.returns
            ret.append(dict(phase=ph,n=n,slot=j,edge=hit,last=int(r.stop),available=len(ext),returns=int(returns),
                initial3=('short' if len(ext)<3 else 'yes' if all(ext[:3]) else 'no'),
                later3=any(all(ext[l:l+3]) for l in range(len(ext)-2))))
        ecommon=int(min(r.stop,base.stop))
        first=[int(y) for y in (r.edge,base.edge) if y>0]
        for tag,last in [('common',ecommon),('before',min([ecommon]+[v-1 for v in first]))]:
            cmp=[]
            for s in [8,j]:
                v=q[last-k,[0,1,2,3+s]]
                final=abs(measures(v)[0][0])
                peak=np.max(z['peaks'][:last-k,s])
                cmp.append((peak,final))
            ecc.append(dict(phase=ph,n=n,slot=j,window=tag,end=last,peak0=cmp[0][0],peak1=cmp[1][0],
                       diff=cmp[1][0]-cmp[0][0],final0=cmp[0][1],final1=cmp[1][1],final_diff=cmp[1][1]-cmp[0][1]))
    for j,nb in [(9,10),(12,12)]:
        for i,w in [(0,0),(4,.5)]:
            g=sub.loc[[8,i,j+2,j+(i==4)]]
            for name in ['raw','smooth']:
                cut=g.cut.min()-(0 if name=='raw' else .5*H)
                y=g[name].to_numpy()
                mask=~(y<=cut)
                coeff=np.array([1,-1,-1,1])
                observed=np.where(mask,cut,y)@coeff
                signs=set(coeff[mask])
                status={frozenset({1}):'lower',frozenset({-1}):'upper',frozenset({-1,1}):'unbounded',frozenset():'observed'}[frozenset(signs)]
                intr.append(dict(phase=ph,n=n,mode=name,w11=w,neighbor=nb,common=cut,known=status,
                              value=observed if status!='unbounded' else np.nan,restricted=observed))
for name,rows in [('amplitudes',amp),('eccentricity',ecc),('persistence',ret),('bounds',intr)]:
    pd.DataFrame(rows).to_csv(f'part2/{name}.csv',index=False)
u=pd.DataFrame(intr)
ref=pd.read_csv('part2/interaction.csv').query('span==1500')
both=u.merge(ref,on=['phase','n','neighbor','w11','mode'],validate='one_to_one')
np.testing.assert_allclose(both.restricted,both.I,rtol=0,atol=1e-7)
print('uncapped',u.groupby(['w11','known']).size().to_dict())
print('persistence',pd.DataFrame(ret).initial3.value_counts().to_dict())
print('amplitude ranges',pd.DataFrame(amp).groupby('phase')[['ten','twelve']].agg(['min','median','max']))
print(pd.DataFrame(ecc).query('slot==0')[['phase','n','window','diff','final_diff']].round(5).to_string(index=False))
