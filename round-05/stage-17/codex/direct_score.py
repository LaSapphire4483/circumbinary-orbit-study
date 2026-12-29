from direct import *
def go():
    main=pd.read_csv('gains.csv',float_precision='round_trip');m=pd.read_csv('matrices.csv',float_precision='round_trip')
    inp,meta=starts();checks=[];out=[]
    for j,n in itertools.product(range(4),G):
        seed=['C128','N96'][j//2];src='CN'[j%2]
        with load(path/f'base{j}_{n}.npz') as z:
            x=z['edges'];w=z['stats'];b=z['dense']
            assert np.isfinite(x).all() and np.isfinite(b).all() and bits(x[0],inp[j])
            assert not z['timeout'] and int(z['n'])==n and int(z['base'])==j
            assert x.shape==(21,4,4) and b.shape==(20,256,4,4) and bits(x[1:],b[:,-1])
            assert (w[:,:,0]==n).all() and (w[:,:,1]==0).all() and w[:,:,2].max()<=.44
            checks.append(dict(base=j,seed=seed,source=src,n=n,steps=int(w[:,:,0].sum()),guards=int(w[:,:,1].sum()),max_stage_e=w[:,:,2].max()))
        def ref(wh):
            with load('data/'+seed+'_1720_'+wh+'_base_'+str(n)+'.npz') as z:return z['state'][:21]
        c,d=ref('C'),ref('N');center=c if src=='C' else d
        diff=(c-d)/units;D=norm(diff)
        for k in [0,2]:
            p=meta[2*j+k//2];eps=p['eps'];key=dict(seed=seed,source=src,n=n,eps=eps)
            a=x[:,k];b=x[:,k+1];z=(b-a)/units;signal=norm(z);gain=signal/signal[0];assert p['step']==signal[0]
            mid=norm(((b-center)+(a-center))/units)/signal
            pred=z/signal[0]*D[0];rel=norm(pred-diff)/D
            for ix in range(21):
                meta0=dict(**key,t=1720+ix)
                def row(f):
                    h=f[(f.model=='Y')&(f.seed==seed)&(f.source==src)&(f.n==n)&(f.eps==eps)&(f.t==1720+ix)];assert len(h)==1
                    return h.iloc[0]
                y=row(main);r=row(m)
                M=np.array([[r['M'+str(l)+str(a)]for a in range(4)]for l in range(4)])
                v=diff[0]/D[0]
                amp=norm((M*v[None,:]).T).sum()/norm(M@v)
                out.append(dict(**meta0,dir_error=p['orientation'],actual_gain=D[ix]/D[0],gain=gain[ix],rel=rel[ix],mid=mid[ix],signal=signal[ix],
                    axis_gain=y.G,axis_rel=y.rel_res,axis_S=y.S,cancellation=amp,difference=norm(z[ix]/signal[0]-M@v)))
    tab('diag/integrity',checks)
    f=pd.DataFrame(out);g=f.groupby(['seed','source','t']);f['spread']=g.gain.transform('max')/g.gain.transform('min')
    f['resolved']=(f.spread<=1.1)&(g.mid.transform('max')<=.1)&(g.signal.transform('min')>1.e-12)
    f['closure']=f.resolved & (f.rel<=.2)
    f.to_csv('diag/direct.csv',index=False)
    t=f[f.t==1740];t.to_csv('diag/end.csv',index=False)
    n=t.query('seed=="N96" and eps==1e-7')
    assert len(n)==4 and len(t)==16 and sum(c['steps'] for c in checks)==71680000
    print('Diagnostics only',len(t),'endpoint rows. D1',t.closure.sum(),'/ 16. D2',(n.rel<n.axis_rel).sum(),'/ 4.')
if __name__=='__main__':go()
