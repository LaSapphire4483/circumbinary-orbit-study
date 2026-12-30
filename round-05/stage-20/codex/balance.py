"""B2. All 256 right endpoints, their edges and the separately propagated sources."""
from valleys import *
from analysis19 import windows as blocks, J
def inner(x,y):return np.sum(x*y)
def rms(x):return size(x)/np.sqrt(len(x))
def logproj(a,b,w):
    # log of norm b minus log of norm a. All dot products include time.
    x,y=size(a),size(b)
    factor=np.log1p((y-x)/x)/(y-x) if y!=x else 1/x
    return inner(a+b,w)/(x+y)*factor
def build(j,n,bg):
    with np.load(f'raw/pair_{j}_{n}.npz') as z:
        assert int(z['rc'])==0 and z['complete']==1740 and same(z['initial'],start(j))
        assert z['j']==j and z['n']==n and z['exact'].all()
        old=[]
        for k in (0,1):
            y=oldsamples(j,n,k)
            assert sha(y.tobytes())==z['hash20'][k] and sha(oldfile(j,n,k).read_bytes())==z['inputs'][k]
            old.append(y)
        data=old+[z['half'].reshape(20,256,6,4)]
        split=z['split'].reshape(5120,2,2,2,4)/units
        S=np.concatenate([np.zeros((1,2,2,2,4)),split])
        assert S.shape==(5121,2,2,2,4) and np.isfinite(S).all()
        stats=z['stats']; assert stats.shape==(20,14) and (stats[:,12]==n).all()
    row=centres.iloc[j];w=row.alpha;f={};key=meta20(j,n)
    for k,x in enumerate(data):
        name=modes[k];z=np.vstack([initial(j)[None],x.reshape(-1,6,4)])
        assert np.isfinite(z).all()
        y=(z[:,0]-bg[:,:2].mean(1))/units
        R=y[:,:2];phase=np.column_stack([y[:,2:],-R/norm(R)[:,None]**3]);phase/=norm(phase)[:,None]
        M=(z[:,1:5]/units).transpose(0,2,1)
        a=(M@vec(row,'t'))*np.sqrt(1-w*w);b=(M@vec(row,'n'))*w;D=z[:,5]/units
        mv=M@v0[j];delta=norm(mv-D)
        assert np.min([norm(v).min()for v in [D,mv,a,b]])>1.e-12
        st=stats[:,4*k:4*k+4];sv=np.linalg.svd(M,compute_uv=False)
        sym=np.linalg.norm(M.transpose(0,2,1)@J@M-J,axis=(1,2))
        assert st[:,0].max()<=.44**2 and st[:,1].max()<=.21**2 and st[:,2].min()>0 and st[:,3].max()<5
        guards.append(dict(**key,model=name,steps=20*n,stop=1740,guards=0,min_a=st[:,2].min(),max_a=st[:,3].max(),
            max_e=np.sqrt(st[:,0].max()),max_h=np.sqrt(st[:,1].max()),condmax=(sv[:,0]/sv[:,3]).max(),symmax=sym.max(),
            scaled_sym_max=(sym/sv[:,0]**2).max(),colabs=delta.max(),colrel=(delta/norm(D)).max(),minG=norm(D).min(),exact_reference=k!=2))
        f[k]=a,b,D,mv,phase,y
    return f,S
def calc(j,n,base,sources,ref):
    ids=meta20(j,n)
    for window,ix in blocks.items():
        key=dict(**ids,window=window)
        sections=[[q[ix]for q in base[k]]for k in range(3)]
        qs=[];num=True
        for k,(a,b,D,mv,p,y)in enumerate(sections):
            ca,cb=size(a),size(b);q=np.log(ca/cb);qs.append(q)
            x=ref[k][2][ix]
            near=size(a+b)/(ca+cb)
            proj=lambda u:np.sum(np.sum(u*p,axis=1)**2)/size(u)**2
            pa=proj(a);pb=proj(b)
            gate=err(mv,D)<=.01 and err(D,x)<=.10 and min(rms(a),rms(b),rms(D))>1e-12
            num &= gate
            geo.append(dict(**key,model=modes[k],q=q,A=rms(a),B=rms(b),ratio=ca/cb,G=rms(D),
                dev_deg=np.degrees(2*np.arcsin(min(1.,.5*size(a/ca+b/cb)))),rho=near,phaseA=pa,phaseB=pb,
                near=near<=.02,phase=min(pa,pb)>=.9,dx=rms(D-x),gridrel=err(D,x),chkabs=rms(mv-D),chkrel=err(mv,D),gate=gate))
        dq=qs[1]-qs[0];mid=qs[2]-.5*(qs[1]+qs[0]);logs=[]
        for h in (0,1):
            logs.append(np.log(size(sections[1][h])/size(sections[0][h])))
        strength.append(dict(**key,base=qs[0],half=qs[2],off=qs[1],dq=dq,mid=mid,mid_rel=abs(mid/dq)if dq!=0 else np.nan,
            between=min(qs[:2])<qs[2]<max(qs[:2]),lnA=logs[0],lnB=logs[1],G_ratio=rms(sections[1][2])/rms(sections[0][2]),
            trajectory_difference=rms(sections[1][5]-sections[0][5]),gate=num))
        for r in (0,1):
            z={};terms=np.zeros((2,2));vecgate=True
            for h,hname in enumerate(('A','B')):
                a=sections[0][h];b=sections[1][h]
                e=sources[ix,r,h,0];p=sources[ix,r,h,1]
                rel=size(e+p-(b-a))/max(size(a),size(b))
                vecgate &= rel<=1e-4
                terms[h]=[logproj(a,b,v)for v in (e,p)]
                z.update({hname+'_'+nm:v for nm,v in dict(E=terms[h,0],P=terms[h,1],normE=rms(e),normP=rms(p),
                    dU=rms(b-a),v_abs=rms(e+p-(b-a)),v_rel=rel,log_error=abs(terms[h].sum()-logs[h])).items()})
            e,p=terms[0]-terms[1];cl=abs(e+p-dq)
            share=abs(dq)/(abs(e)+abs(p)) if abs(e)+abs(p)>1e-12 else np.nan
            which='small' if abs(dq)<.001 else ('E'if abs(e)>=2*abs(p) and e*dq>0 else ('P'if abs(p)>=2*abs(e)and p*dq>0 else 'mixed'))
            paths.append(dict(**key,r=r,**z,E=e,P=p,delta=dq,scalar_error=cl,remaining=share,opposed=e*p<0,candidate=which,
                gate=num and vecgate and cl<=1e-4))
def summarize():
    ready();bg=bg256()
    for j in range(4):
        data={n:build(j,n,bg) for n in grids}
        for n in grids:calc(j,n,*data[n],data[128000][0])
    g=save('geometry',geo);d=save('strength',strength);a=save('guards',guards)
    t=pd.DataFrame(paths)
    t['Ediff']=np.nan;t['Pdiff']=np.nan;t['resolved']=False
    for _,s in t.groupby(['center','window','r']):
        x,y=s.sort_values('n').to_dict('records')
        ok=all(s.gate) and x['candidate']==y['candidate']
        for f in ('E','P'):
            diff=abs(x[f]-y[f]);t.loc[s.index,f+'diff']=diff
            ok=ok and diff<=max(.0001,.10*abs(y[f]))
        t.loc[s.index,'resolved']=ok
    t.to_csv('paths.csv',index=False)
    verdicts=[]
    for (j,w),s in t.groupby(['center','window'],sort=False):
        x,y=s[s.n==128000].sort_values('r').to_dict('records')
        group=g[(g.center==j)&(g.window==w)]
        endpoint=group[group.model!='Half']
        stable=all(z.near.nunique()==1 and z.phase.nunique()==1 for k,z in endpoint.groupby('model'))
        verdict='unresolved'if not all(s.resolved) or not stable else (x['candidate'] if x['candidate']==y['candidate']else 'path-dependent')
        verdicts.append(dict(**meta(j),window=w,decision=verdict,r0=x['candidate'],r1=y['candidate'],delta=x['delta'],E0=x['E'],P0=x['P'],E1=y['E'],P1=y['P']))
    result=save('dominance',verdicts)
    for tab,cols in [(result,'center window decision delta E0 P0 E1 P1'),(d[d.n==128000],'center window base half off mid_rel between lnA lnB'),(g[(g.n==128000)&(g.model=='Half')],'center window rho phaseA phaseB')]:
        print(tab[tab.window.isin(['1740','late'])][cols.split()].to_string(index=False))
    print('Maximum errors',t[['A_v_rel','B_v_rel','scalar_error','Ediff','Pdiff']].max(),g[['gridrel','chkrel']].max())
    print('Guards',a.steps.sum(),a[['min_a','max_e','max_h','condmax','symmax','colrel']].max())
if __name__=='__main__':
    geo=[];strength=[];guards=[];paths=[]
    summarize()
