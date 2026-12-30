"""Read two sealed studies. Rebuild both responses in the same metric; window left ends excluded."""
from support import *
J=np.kron([[0.,1.],[-1.,0.]],np.eye(2))
bg=bg256();M0=bg[:,:2].mean(axis=1)
windows={str(m):slice(256*(m-1720),256*(m-1720)+1)for m in range(1720,1741)}
early=slice(1,1281);late=slice(3841,None);full=slice(1,None)
windows.update(early=early,late=late,all=full)
labels={'1730':'1730','1740':'1740','late':'late_1735_1740','all':'full_5120'}
def unpack(x):
    return x[:,0],(x[:,1:5]/units).transpose(0,2,1),x[:,5]/units
def load(team,j,n,model):
    h=meta(j);fine=(j>=2 and model=='Y');ext=None
    if team=='C':
        with np.load(CO/f'raw/{model}_{j}_{n}.npz')as z:
            assert z['model']==model and z['center']==j and z['n']==n and not z['timeout'] and z['stopped']==1740
            assert same(z['initial'],initial(j)) and z['blocks'].tolist()==[hashes[k]for k in range(1720,1740)]
            stats=z['stats'];assert (stats[:,4]==n).all() and stats[:,0].max()<=.44**2 and stats[:,1].max()<=.21**2 and stats[:,2].min()>0 and stats[:,3].max()<5
            y,M,D=unpack(pre(z['initial'],stack(z['samples'])))
            if fine:ext=unpack(stack(z['extra']))
            else:assert not z['extra'].size
    else:
        with np.load(ND/f"states/{model}_{h['seed']}_{h['source']}_{n}.npz")as z:
            assert z['model']==model and z['center']==j and z['seed']==h['seed'] and z['source']==h['source'] and z['steps_per_seg']==n and z['total_steps']==20*n and z['completed_segs']==20 and z['total_guards']==0 and z['guard_reason']==0
            vals=[]
            for name in ('y','M','xi'):
                a=z[name+'_edges'];b=z[name+'_dense'];assert same(a[1:],b[:,-1])
                vals.append(pre(a[0],stack(b)))
            y,M,D=vals
            if fine:
                assert z['fine_start']==1729 and z['fine_per_seg']==6400
                ext=tuple(stack(z[k+'_fine'])for k in ('y','M','xi'))
    assert same(y[0],base[j]) and np.array_equal(M[0],np.eye(4)) and mag(D[0]-v0[j])<4e-16
    if model=='Y':assert same(y,old(team,j,n))
    if fine:
        ext=tuple(pre(q[2304],p)for q,p in zip((y,M,D),ext))
        for a,b in zip(ext,(y,M,D)):assert len(a)==12801 and np.isfinite(a).all() and same(a[::25],b[2304:2817])
    assert len(y)==len(M)==len(D)==5121 and all(np.isfinite(r).all() for r in (y,M,D))
    return (y,M,D),ext
def magnitude(q):return frob(q)
def inner(a,b):return np.sum(a*b)
def weight(T,N):return -inner(T,N)/inner(N,N)
def normratio(a,b):return frob(a-b)/frob(b)
def largest(a):return frob(a.reshape(len(a),-1),axis=1).max()
def point(T,N,alpha):
    a=T*np.sqrt(1-alpha**2);b=N*alpha
    return mag(a+b)/(mag(a)+mag(b))
def geom(T,N,W,alpha,F):
    A=T*np.sqrt(1-alpha**2);B=N*alpha;C=W*np.sqrt(1-alpha**2)
    a=frob(A);b=frob(B);den=frob(A+B)
    assert min(a,b,den,frob(C),frob(A-B),frob(C+B))>1e-12
    da=frob(A/a+B/b);db=frob(A/a-B/b)
    x=(a-b)**2/den**2;z=a*b*da**2/den**2
    assert abs(x+z-1)<1e-9
    hi,lo=np.linalg.svd(np.column_stack((T.ravel(),N.ravel()))/np.sqrt(len(T)),compute_uv=False)
    def proj(t):return np.sum(np.sum(t*F,axis=1)**2)/inner(t,t)
    q=dict(A=rms(A),B=rms(B),net=rms(A+B),rho=den/(a+b),length_share=x,angle_share=z,
           deviation=2*np.rad2deg(np.arctan2(da,db)),phase_T=proj(T),phase_N=proj(N),phase_W=proj(W),signed_phase=inner((T*F).sum(1),(N*F).sum(1))/(frob(T)*frob(N)),
           sigma_hi=hi,sigma_lo=lo,sv_ratio=lo/hi,rho_flip=frob(A-B)/(a+b),rho_turn=frob(C+B)/(frob(C)+b),G_flip=rms(A-B),G_turn=rms(C+B))
    return dict(**q,near=q['rho']<=.02,phase=min(q['phase_T'],q['phase_N'])>=.9)
def measure(k,blocks):
    who,j,n,model=k;y,M,D=blocks
    t,normal,w,a=directions(j);T=M@t;N=M@normal;W=M@w
    u=(y if model=='K' else y-M0)/units
    f=np.c_[u[:,2:],-u[:,:2]/mag(u[:,:2])[:,None]**3];f/=mag(f)[:,None]
    diff=D-M@v0[j]
    sv=np.linalg.svd(M,compute_uv=False);cond=sv[:,0]/sv[:,-1]
    sym=frob(M.transpose(0,2,1)@J@M-J,axis=(1,2))
    c0=a/np.sqrt(1-a*a);c1=weight(T[early],N[early]);c2=weight(T[late],N[late])
    fits[k]=c1;cy=fits[who,j,n,'Y'] if model!='K' else c1
    def residual(c):return rms(T[late]+c*N[late])
    r=residual(0);v=refkey(j,n,who,model)
    assert min(r,rms(N[early]),rms(N[late]))>1e-12
    transfers.append(dict(**v,c0=c0,early=c1,late=c2,early_c0=c1/c0,early_Y=cy,early_Y_ratio=c1/cy,
                 R0=r,Rstar=residual(c1),Rorig=residual(c0),Rneg=residual(-c0),Rbest=residual(c2),RY=residual(cy),
                 fit=residual(c1)/r,original=residual(c0)/r,negative=residual(-c0)/r,best=residual(c2)/r,Y_weight=residual(cy)/r,
                 equal_direct=rms(D[late]),equal_flip=residual(-c0)*np.sqrt(1-a*a),equal_turn=rms(W[late]*np.sqrt(1-a*a)+N[late]*a),turn0=rms(W[late]),passes=residual(c1)/r<=.05))
    ratios=point(T,N,a);phase=np.minimum(np.sum(T*f,1)**2/mag(T)**2,np.sum(N*f,1)**2/mag(N)**2)
    for step in (1,256):
        vals=ratios[::step];m=256//step;q=vals<=.02
        marks=np.diff(np.r_[False,q,False].astype(int))
        beg=np.flatnonzero(marks==1);end=np.flatnonzero(marks==-1)
        for i,(b,e) in enumerate(zip(beg,end)):
            episodes.append(dict(**v,per_segment=m,index=i,entry=1720+b/m,last=1720+(e-1)/m,exit=1720+e/m if e<len(q) else np.nan,
                      right_censored=e==len(q),samples=e-b,minimum=vals[b:e].min(),at=1720+(b+vals[b:e].argmin())/m))
        if not len(beg):continue
        ph=np.flatnonzero(phase[::step]>=.90);span=(end-beg).max()
        visits.append(dict(**v,per_segment=m,phase_first=1720+ph[0]/m if len(ph)else np.nan,first=1720+beg[0]/m,exits=len(end)-int(q[-1]),reentries=len(beg)-1,
                          count=q.sum(),fraction=q.sum()/(len(q)-int(m==256)),longest=span,observed_span=(span-1)/m,binned_duration=span/m))
    for name,s in windows.items():
        if model!='K':
            low=raw[who,j,96000,model][2][s];hi=raw[who,j,128000,model][2][s];grid=normratio(low,hi)
        else:grid=0.
        z=geom(T[s],N[s],W[s],a,f[s]);check=rms(diff[s])/rms(D[s])
        quality=grid<=.1 and check<=.01 and rms(D[s])>1e-12
        rec=dict(**v,window=name,**z,G=rms(D[s]),column=check,column_abs=rms(diff[s]),grid=grid,sym=sym[s].max(),cond=cond[s].max(),
               max_pt_check=(mag(diff[s])/mag(D[s])).max(),quality=quality)
        metrics.append(rec);by[k,name]=rec
def finework(k,x):
    who,j,n,model=k;v=refkey(j,n,who,model)
    y,M,D=x
    for m in (64,256,1280,6400):
        step=6400//m;d=D[::step];M1=M[::step];g=mag(d);ix=g.argmin()
        r=interval(g,m)
        dx=mag(d[ix]-M1[ix]@v0[j])
        real={p:M1@response(who,j,n,p)[1]for p in (7,8)}
        dips.append(dict(**v,**r,M7=mag(real[7][ix]),M8=mag(real[8][ix]),column_abs=dx,column=dx/g[ix],
                    grid=normratio(fine[who,j,96000,model][2][ix*step],fine[who,j,128000,model][2][ix*step])))
def match(who,j,n,p):
    m='Y';y,M,D=raw[who,j,n,m];h,u,R,ms,mb=response(who,j,n,p)
    sig=actual(who,j,n);actual_dir=M@u
    for tag,s in windows.items():
        if tag=='1720' or tag=='early':continue
        decomp.append(dict(**refkey(j,n,who),window=tag,power=p,h=h,du=mag(u-v0[j]),G=rms(D[s]),Mv=rms(M[s]@v0[j]),
             Mreal=rms(actual_dir[s]),fd=rms(R[s]),gap=rms(sig[s]),direction_delta=rms(M[s]@(u-v0[j])),
             remainder=rms(R[s]-actual_dir[s]),mid=rms(ms[s])/(h*rms(R[s])),Ecol=normratio(D[s],sig[s]),Efd=normratio(R[s],sig[s])))
    if j<2 or who!='C':return
    minus,plus=[int(pair(j,p)[s])//32-j*33 for s in ('minus','plus')]
    Y=wide(j,n,0);yp=wide(j,n,plus);ym=wide(j,n,minus)
    Rw=(yp-ym)/units/h;mw=((yp+ym)*.5-Y)/units*2
    for epoch in [1729,1730,1731]:
        i=(epoch-1720)*256
        supple.append(dict(**refkey(j,n,who),epoch=epoch,power=p,G_old=mag(R[i]),G_real=mag(actual_dir[i]),G_wide=float(mag(Rw[i])),
              old_error=mag(R[i]-actual_dir[i]),wide_error=float(mag(Rw[i]-actual_dir[i])),mid=float(mag(mw[i])/mag(Rw[i])/h),signal=float(mag(Rw[i])*h)))
raw={};fine={};metrics=[];by={};episodes=[];visits=[];fits={};transfers=[];dips=[];decomp=[];supple=[];guards=[]
for k in product('CN',range(4),grids,models):
    q,f=load(*k);raw[k]=q
    if f is not None:fine[k]=f
    guards.append(dict(**refkey(k[1],k[2],k[0],k[3]),steps=k[2]*20,end=1740,**geometry_guard(q[0],bg)))
for k,q in raw.items():measure(k,q)
for j in range(4):
    k=('K',j,0,'K');measure(k,unpack(control(j,np.arange(5121)/256)))
for k,x in fine.items():finework(k,x)
for x in product('CN',range(4),grids,[7,8]):match(*x)
save('B_guards',guards);save('B_timing',visits);save('B_episodes',episodes);save('B_splits',transfers)
a=save('B_geometry',metrics);save('B_decomp',decomp);save('B_dips',dips);save('posthoc_wide',supple)
print('main',len(a),'calls',a.quality.sum(),'passed')
# Match only same source, previous history, grid, model, and epoch. Relative differences use Codex as the descriptive denominator.
common=[];altrows=[];fg=[];hyp=[];sub=[]
for j,n,m in product(range(4),grids,models):
    kc=('C',j,n,m);kn=('N',j,n,m)
    y,U1,R=raw[kc];z,U2,S=raw[kn]
    for w,s in windows.items():
        rc=by[kc,w];rn=by[kn,w]
        ok=all(by[(who,j,nn,m),w]['quality']for who,nn in product('CN',grids))
        votes=lambda key:len(set(by[(who,j,nn,m),w][key]for who,nn in product('CN',grids)))==1
        common.append(dict(**meta(j),model=m,n=n,window=w,base_max=largest((z[s]-y[s])/units),M_rel=normratio(U2[s],U1[s]),col_abs=rms(S[s]-R[s]),col_rel=normratio(S[s],R[s]),
              max_pt=(mag(S[s]-R[s])/mag(R[s])).max(),G_C=rc['G'],G_N=rn['G'],rho_C=rc['rho'],rho_N=rn['rho'],drho=abs(rc['rho']-rn['rho']),
              dproj=max(abs(rc[k]-rn[k])for k in ['phase_N','phase_T']),dshare=abs(rc['length_share']-rn['length_share']),numerical=ok,near_consensus=votes('near'),phase_consensus=votes('phase')))
        if m!='Y':continue
        for who in 'CN':
            k=(who,j,n,m);k2=(who,j,n,'Yminus10');a,M,D=raw[k];b,P,E=raw[k2];r=by[k,w];r2=by[k2,w]
            altrows.append(dict(**refkey(j,n,who),window=w,baseline=rms((b[s]-a[s])/units),map_rel=normratio(P[s],M[s]),column_rel=normratio(E[s],D[s]),rho_Y=r['rho'],rho_off=r2['rho'],
                     G_Y=r['G'],G_off=r2['G'],G_ratio=r2['G']/r['G'],rho_ratio=r2['rho']/r['rho'],loss=r['near'] and not r2['near']))
    # Post-hoc exact feasibility interval in positive c for the same stacked T,N.  No refit of an orbit.
    for who in 'CN':
        k=(who,j,n,m);a,M,D=raw[k];t,normal,w,alpha=directions(j);T=M@t;NN=M@normal;c0=alpha/np.sqrt(1-alpha**2)
        for tag,sl in [('late',late),('1740',windows['1740']),('all',full)]:
            q=.02;z=T[sl];b=NN[sl]
            A=(1-q*q)*inner(b,b);B=inner(z,b)-q*q*frob(z)*frob(b);C=(1-q*q)*inner(z,z)
            delta=B*B-A*C;lo=hi=np.nan
            if delta>=0 and B<0:
                lo=(-B-np.sqrt(delta))/A;hi=(-B+np.sqrt(delta))/A
                for c in (lo,hi):assert abs(frob(z+c*b)/(frob(z)+c*frob(b))-.02)<1e-10
            assert (lo<=c0<=hi)==by[k,tag]['near']
            sub.append(dict(**refkey(j,n,who,m),window=tag,lower=lo,upper=hi,c0=c0,copt=weight(z,b),cstar=fits[k],inside=lo<=c0<=hi,
                            margin=min(hi-c0,c0-lo),rho_at_star=frob(z+fits[k]*b)/(frob(z)+fits[k]*frob(b))))
for who,j,m in product('CN',[2,3],[64,256,1280,6400]):
    a,b=[next(x for x in dips if (x['team'],x['center'],x['cadence'],x['n'])==(who,j,m,n))for n in grids]
    dt=abs(a['minimum']-b['minimum']);dg=abs(a['Gmin']/b['Gmin']-1)
    fg.append(dict(team=who,**meta(j),cadence=m,dt=dt,dG_rel=dg,ok=dt<=1/256 and dg<=.1 and not (a['censored']or b['censored'])and max(a['column'],b['column'])<=.01 and max(a['grid'],b['grid'])<=.1))
for j,n in product((2,3),grids):
    a,M,D=fine['C',j,n,'Y'];b,P,E=fine['N',j,n,'Y']
    t,normal,w,alpha=directions(j)
    for who,L0,X in [('C',M,D),('N',P,E)]:
        A=(L0@t)*np.sqrt(1-alpha**2);B=(L0@normal)*alpha
        df=mag(A)-mag(B);i=mag(X).argmin();ii=np.flatnonzero(df[1:]*df[:-1]<=0);ii=ii[np.argsort(abs(ii-i))]
        h=ii[0] if len(ii) else -1
        hyp.append(dict(**refkey(j,n,who),dip=1729+i/6400,contraction=mag(X[i]),length_delta=df[i],rho=mag(A[i]+B[i])/(mag(A[i])+mag(B[i])),
                       share=df[i]**2/mag(A[i]+B[i])**2,n_switch=len(ii),nearest_swap_L=1729+h/6400 if h>=0 else np.nan,nearest_swap_R=1729+(h+1)/6400 if h>=0 else np.nan,
                       max_cross_col=(mag(E-D)/mag(D)).max(),rel_at_min=mag(E[i]-D[i])/mag(D[i]),abs_at_min=mag(E[i]-D[i])))
c=save('B_matches',common);d=save('B_intervention',altrows);q=save('B_cadences',fg);t=save('posthoc_interval',sub);r=save('posthoc_minima',hyp)
print('matched',len(c),c[['numerical','near_consensus','phase_consensus']].sum())
print(c[c.window.isin(['1740','late','1730','all'])].groupby('window')[['base_max','col_abs','col_rel','M_rel','max_pt','drho','dproj','dshare']].max().to_string())
print('Grids',len(q),q.ok.sum())
print(t.query('team=="C" and n==128000 and window=="late"').to_string(index=False))
print(r.query('n==128000').to_string(index=False))
print('max move',d[d.window=='1740'][['baseline','map_rel','column_rel']].agg(['min','max']))
