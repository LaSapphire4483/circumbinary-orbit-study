"""Independent measurements. RMS uses all right-end samples. Signed vectors at the boundaries."""
from reference import *
axes=['x','y','px','py']
def fields(r,label):
    return np.array([float.fromhex(getattr(r,label+'_'+ax))for ax in axes])
def dim(z):return z/units
def check_vectors():
    for r in targets.itertuples():
        u=fields(r,'v');a=conditions.iloc[r.center];n=fields(a,'n');t=fields(a,'t');w=fields(a,'w')
        s0=states[r.center*33]
        assert bits(s0,np.fromfile('inputs/starts.bin','<f8',count=4,offset=r.center*32))
        x,p=dim(s0-q[420,:2].mean(axis=0)).reshape(2,2)
        # Verify analytic derivative using the energy differential.
        grad=(a.a**2/.3)*2*np.r_[x/norm(x)**3,p]
        assert norm(grad-a.g*n)<1.e-14
        assert abs(grad@u-r.target_da_per_step)<1.e-14 and abs(r.actual_da_per_step-r.target_da_per_step)<1.e-7
        assert abs(norm(u)-1)<1.e-12 and abs(w@t)<1.e-12
        if r.direction=='swap':assert abs(grad@u-conditions.iloc[r.center^2].slope)<1e-12
        if r.direction in ('turn','direct'):assert abs(grad@u-a.slope)<1e-12
def records(tr):
    old=pd.read_csv(prev/'matrices.csv',float_precision='round_trip')
    out=[];detail=[];linear=[];basis=[];diagnostic=[];join=[]
    gridlist=sorted({n for n,k in tr})
    for n,j,power in product(gridlist,range(4),[8,7]):
        ctrl=tr[n,j*33];nr=conditions.iloc[j]
        s,h=nr.seed,nr.source;eps=10.**-power
        old0=old[(old.n==n)&(old.seed==s)&(old.source==h)&(old.eps==eps)].sort_values('t')
        assert len(old0)==21 and list(old0.t)==list(range(1720,1741))
        M=old0[['M'+str(a)+str(b)for a,b in product(range(4),repeat=2)]].to_numpy().reshape(21,4,4)
        z=dict(model='Kepler'if n==0 else 'Y',center=j,seed=s,source=h,n=n,power=power)
        ca=(j//2)*66;delta=dim(tr[n,ca]-tr[n,ca+33]).astype(float)
        D0=norm(delta[0]);R={};v={};keys={};y=targets[(targets.center==j)&(targets.power==power)]
        for r in y.itertuples():
            label=r.direction;k=dict(**z,direction=label);keys[label]=k
            mn,pl=(tr[n,num//32]for num in [r.minus,r.plus])
            d=dim(pl-mn).astype(float);mid=dim((pl-ctrl)+(mn-ctrl)).astype(float)
            mag=norm(d);lm=mag[0];assert abs(lm-r.step)<1e-15 and np.all(mag>0)
            U=d/lm;R[label]=U;v[label]=fields(r,'v')
            assert norm(U[0]-v[label])<1e-7
            gain=norm(U);midnorm=norm(mid)
            pred=M@U[0];pred_res=norm(pred-U[::256])/gain[::256]
            for ix in range(21):
                i=256*ix;time=1720+ix
                out.append(dict(**k,t=time,G=gain[i],mid=midnorm[i]/mag[i],signal=mag[i],h=lm,Gpos=norm(U[i,:2]),Gmom=norm(U[i,2:])))
                detail.append(dict(**k,t=time,**{f'R_{u}':c for u,c in zip(axes,U[i])},prior_matrix_gain=norm(pred[ix]),prior_matrix_error=pred_res[ix]))
                if label=='direct':
                    diagnostic.append(dict(**k,t=time,G=gain[i],actual=norm(delta[i])/D0,res=norm(U[i]*D0-delta[i])/norm(delta[i]),prior_vector_error=norm(M[ix]@delta[0]-delta[i])/norm(delta[i]),D0=D0,Dt=norm(delta[i])))
            out.append(dict(**k,t=0,G=rms(gain[1:]),mid=rms(midnorm[1:])/rms(mag[1:]),signal=min(mag[1:]),h=lm,Gpos=rms(norm(U[1:,:2])),Gmom=rms(norm(U[1:,2:]))))
            if label=='direct':diagnostic.append(dict(**k,t=0,G=rms(gain[1:]),actual=rms(norm(delta[1:]))/D0,res=rms(norm(U[1:]*D0-delta[1:]))/rms(norm(delta[1:])),prior_vector_error=None,D0=D0,Dt=rms(norm(delta[1:]))))
        assert len(R)==8
        for lab in ('direct','flip','swap','swaprev','turn'):
            tangent='turn0' if lab=='turn' else 'flat'
            b={'direct':nr.alpha,'flip':-nr.alpha,'swap':nr.swap_alpha,'swaprev':-nr.swap_alpha,'turn':nr.alpha}[lab]
            assert norm(v[lab]-np.sqrt(1-b*b)*v[tangent]-b*v['normal'])<2e-13
            part=np.sqrt(1-b*b)*R[tangent];normal=b*R['normal'];recon=part+normal
            error=recon-R[lab];k=keys[lab]
            # Each RMS angle is the angle in the stacked time-by-coordinate space.
            for t0 in [*range(1720,1741),0]:
                i0=(t0-1720)*256 if t0 else slice(1,None)
                av=part[i0];bv=normal[i0];tot=recon[i0];truth=R[lab][i0]
                def length(X):return float(norm(X)) if t0 else rms(norm(X))
                na,nb,nt,nobs=map(length,[av,bv,tot,truth])
                cos=(av*bv).sum()/(na*nb*(1 if t0 else 5120))
                row=dict(**k,t=t0,tangent=tangent,b=b,termT=na,termN=nb,angle_deg=np.degrees(np.arccos(np.clip(cos,-1,1))),predicted=nt,observed=nobs,
                         error=length(error[i0])/nobs,cancel_ratio=(na+nb)/nt,cancel_fraction=(na+nb-nt)/(na+nb))
                linear.append(row)
                if t0:
                    basis.append(dict(**k,t=t0,**{p+'_'+u:val for p,v0 in [('T',av),('N',bv),('sum',tot),('measured',truth)] for u,val in zip(axes,v0)}))
    return (out,detail,linear,basis,diagnostic)
def scores(tr):
    rows,vectors,recon,terms,direct=records(tr)
    a=tab('gains',rows);tab('response_vectors',vectors);b=tab('reconstruction',recon);tab('terms',terms);d=tab('direct',direct)
    dimcols=['model','center','direction','t'];gates=[]
    for key,gp in a.groupby(dimcols):
        def ratio(vals):return max(vals)/min(vals)
        rg=max(ratio(u.G)for _,u in gp.groupby('power'))
        rs=max(ratio(u.G)for _,u in gp.groupby('n'))
        ra=ratio(gp.G)
        assert len(gp)==(4 if key[0]=='Y' else 2)
        signal=min(gp.signal);mid=max(gp.mid)
        gates.append(dict(**dict(zip(dimcols,key)),signal=signal,mid=mid,amplitude=rs,resolution=rg,all_ratio=ra,eligible=signal>1.e-12 and mid<=.1 and ra<=1.10))
    gc=tab('quality',gates)
    c=a.merge(gc[dimcols+['eligible']],on=dimcols,validate='m:1')
    p=b.merge(c[['model','center','direction','t','n','power','eligible']],on=dimcols+['n','power'],validate='1:1')
    z=gc.set_index(dimcols)
    p['all_eligible']=[r.eligible and z.loc[(r.model,r.center,r.tangent,r.t),'eligible'] and z.loc[(r.model,r.center,'normal',r.t),'eligible'] and r.observed>1e-12 for r in p.itertuples()]
    p['closure']=p.all_eligible & (p.error<=.20)
    p.to_csv('reconstruction.csv',index=False)
    c.to_csv('gains.csv',index=False)
    if len(c[c.model=='Y']):
        test=d[(d.model=='Y')&(d.t==1740)].copy();test['eps']=test.power.map({7:1e-7,8:1e-8})
        m=test.merge(pd.read_csv(prev/'diag/end.csv',float_precision='round_trip'),on=['seed','source','n','eps'],validate='1:1')
        assert len(m)==16 and max(abs(m.G-m.gain))<1e-10 and max(abs(m.res-m.rel))<1e-9
    print('Analysis cells',len(c),'closure cells',len(p))
    print(gc.query('t==1740').groupby(['model','direction']).agg({'eligible':'sum','mid':'max','all_ratio':'max'}).to_string())
if __name__=='__main__':
    check_vectors()
    old_control()
    tr,_=readall();tr.update(cloud());scores(tr)
