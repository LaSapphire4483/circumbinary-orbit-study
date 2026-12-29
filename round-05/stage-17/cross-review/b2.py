"""Compute central-difference columns from raw inertial samples and check the two propagation codes on identical rows."""
from common import *
def calc():
    mat=[];isig=[];results=[];wins=[];signals=[];keepers=[]
    meta=read(SH/'perturbed.csv').set_index('offset')
    for team in 'CN':
        states={}
        for r in plan:
            if r['start']!='1720':continue
            x,y=raw(team,r);u=np.vstack([x[0],y[:20].reshape(-1,4)])
            ident=(r['seed'],r['source'],int(r['steps_per_segment']))
            if r['study']=='B2':
                o=meta.loc[int(r['offset'])];ident+=(o.axis,o.epsilon,o.sign)
            assert ident not in states;states[ident]=u
        for s,h,n,ep in product(seeds,'CN',grids,epses):
            z=dict(team=team,seed=s,source=h,n=n,eps=ep)
            w=states[s,h,n];diff=(states[s,'C',n]-states[s,'N',n])/scale
            d0=diff[0];v=d0/norm(d0)
            M=[];ms=[];minimum=[]
            for j,label in enumerate(('x','y','px','py')):
                pl=states[s,h,n,label,ep,1];mn=states[s,h,n,label,ep,-1]
                dy=(pl-mn)/scale;actual=dy[0,j];assert np.count_nonzero(dy[0])==1 and actual>0.
                col=dy/actual;M.append(col)
                ratio=norm(((pl-w)+(mn-w))/scale)/norm(dy);ms.append(ratio);minimum.append(norm(dy))
                isig.append(dict(**z,axis=label,step=actual,inscale=actual/(2*ep),mid=ratio[-1],mid_peak=max(ratio[256::256]),gain=norm(col[-1])))
            M=np.stack(M,axis=-1)
            assert equal(M[0],np.eye(4));mid=np.max(ms,axis=0);minsig=np.min(minimum,axis=0)
            S0=np.sqrt(np.einsum('ijk,ijk->i',M,M)/4)
            # Extended precision summation as a sensitivity check of the projection.
            pred=(M.astype(np.longdouble)@v.astype(np.longdouble)).astype(float)
            g0=norm(pred);a0=g0/S0
            delta=norm(diff);res=norm(pred*norm(d0)-diff)
            wins.append(dict(**z,S=rms(S0[1:]),G=rms(g0[1:]),A=rms(g0[1:])/rms(S0[1:]),D=rms(delta[1:]),res=rms(res[1:])/rms(delta[1:])))
            for t0 in range(21):
                i=t0*256;A=M[i];u,sv,r=np.linalg.svd(A);det=np.linalg.det(A);proj=abs(r@v)
                assert np.isclose(norm(sv*proj),g0[i],rtol=1.e-7)
                assert abs(norm(sv)/2-S0[i])<1.e-8
                rc=dict(**z,t=t0+1720);mat.append(dict(**rc,**{f'M{a}{b}':A[a,b] for a,b in product(range(4),repeat=2)}))
                results.append(dict(**rc,S=S0[i],G=g0[i],A=a0[i],mid=mid[i],min_signal=minsig[i],D=delta[i],gain=delta[i]/norm(d0),res=res[i]/delta[i],
                    det=det,**{'sigma'+str(j+1):sv[j] for j in range(4)},proj1=proj[0],cancellation=norm((A*v[None,:]).T).sum()/g0[i]))
            signals.append(pd.DataFrame(dict(**z,t=1720+np.arange(len(mid))/256,S=S0,G=g0,A=a0,mid=mid,res=res/delta)))
    tab=write('response',results)
    write('matrices',mat);write('axis',isig)
    pd.concat(signals,ignore_index=True).to_csv('response_dense.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    for key,m in tab.groupby(['team','seed','source','t']):
        assert len(m)==4
        z=dict(zip(['team','seed','source','t'],key))
        for col in ['S','G']:
            z[col+'_all']=m[col].max()/m[col].min()
            for f,tag in [('eps','grid'),('n','size')]:
                g=m.groupby(f)[col]
                z[col+'_'+tag]=max(g.max()/g.min())
        z.update(mid=m.mid.max(),min_signal=m.min_signal.min(),res=m.res.max())
        z['S_pass']=z['mid']<=.10 and max(z['S_grid'],z['S_size'])<=1.10
        z['SG_pass']=z['S_pass'] and max(z['G_grid'],z['G_size'])<=1.10 and z['min_signal']>1e-12
        z['joint']=z['SG_pass'] and z['res']<=.20
        z['strict']=z['joint']and max(z['S_all'],z['G_all'])<=1.10
        keepers.append(z)
    gates=write('quality',keepers)
    for i,f in [('edges',tab),('windows',write('response_windows',wins))]:
        keys=['team','source','n','eps']+(['t']if i=='edges'else[])
        z=f[f.seed=='C128'].merge(f[f.seed=='N96'],on=keys,suffixes=('_c','_n'),validate='one_to_one')
        for k in ['S','G','A']:z[k+'_ratio']=z[k+'_c']/z[k+'_n']
        assert np.allclose(z.S_ratio*z.A_ratio,z.G_ratio)
        z.to_csv(f'ratios_{i}.csv',index=False)
    x=tab[tab.t==1740]
    r=x[x.team=='C'].merge(x[x.team=='N'],on=['seed','source','n','eps'],suffixes=('_C','_N'),validate='one_to_one')
    for co in ['S','G','A','sigma1','res']:r[co+'_ratio']=r[co+'_C']/r[co+'_N']
    r.to_csv('matched_b2.csv',index=False)
    print('S cross solver max relative',max(abs(r.S_ratio-1)),'G ratio',r.G_ratio.min(),r.G_ratio.max())
    print(gates[gates.t==1740].to_string(index=False))
    print('Common passes',gates.groupby('t').joint.all().loc[lambda f:f].index.tolist())
    print('Endpoint ranges')
    print(x.groupby(['team','seed']).agg({c:['min','max'] for c in ['S','G','mid','res']}).to_string())
    d=x.pivot(index=['team','seed','source','n'],columns='eps',values=['det','sigma4'])
    for k in ['sigma4','det']:
        r0=abs(d[k][1e-7]/d[k][1e-8])
        print(k,'relative scale',r0.groupby(level=[0,1]).agg(['min','max']).to_string())
if __name__=='__main__':calc()
