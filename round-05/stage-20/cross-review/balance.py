"""Reconstruct synchronized trajectories and signed log-length budgets independently."""
from common import *
import timing
J=np.kron([[0.,1.],[-1.,0.]],np.eye(2))
windows={str(k):slice((k-1720)*256,(k-1720)*256+1)for k in range(1720,1741)}
windows.update(late=slice(-1280,None),full=slice(1,None))
internal=['Y','Half','Yminus10']
def rms(z):return size(z)/np.sqrt(len(z))
def inner(a,b):return np.sum(a*b)
def pre(x,y):return np.concatenate([x[None],y])
def action(M,x):return sum(M[...,i]*x[i]for i in range(4))
def load_native(j,n):
    z=getfile(j,n,3)
    e=z['edges_80'];h=z['dense_48'].reshape(-1,48)
    assert not e[0,48:].any() and same(e[1:,48:],h[255::256,16:])
    assert z['coupled_vs_standalone_edge_bits']==0
    t,b,alpha,w=coeff(j)
    a0=pre(e[0,48:],h[:,16:]).reshape(5121,2,2,2,4)
    cc={};nn={}
    with np.load(P/f'raw/pair_{j}_{n}.npz')as c:
        assert (c['stats'][:,12]==n).all() and not c['rc']and c['complete']==1740
        sc=pre(c['initial'][72:].reshape(2,2,2,4),c['split'].reshape(-1,2,2,2,4))/units
        for k in range(3):
            nz=getfile(j,n,k)
            assert nz['lam']==k/2 and nz['source']==meta(j)['source']and nz['seed']==seed(j)
            if k==1:cx=c['half'].reshape(-1,6,4)
            else:
                with np.load(C19(j,n,k))as y:cx=y['samples'].reshape(-1,6,4)
                assert sha(cx.tobytes())==c['hash20'][k//2]
            cc[k]=timing.keyold(pre(c['initial'][k*24:k*24+24].reshape(6,4),cx))
            nz0=[]
            for label in ('y','M','xi'):
                u=nz[label+'_edges'];v=nz[label+'_dense']
                assert same(u[1:],v[:,-1])
                nz0.append(pre(u[0],v.reshape(-1,*u.shape[1:])))
            nn[k]=tuple(nz0)
            if k!=1:
                with np.load(N19(j,n,k))as y:
                    for name in ['y','M','xi']:
                        for suf in ('_dense','_edges'):assert same(nz[name+suf],y[name+suf])
                assert same(e[:,k*12:k*12+24],np.column_stack([nz['y_edges'],nz['M_edges'].reshape(21,16),nz['xi_edges']]))
                M=nn[k][1][1:];A=action(M,t)*w;B=action(M,b)*alpha
                assert same(A,h[:,8*(k//2):8*(k//2)+4]) and same(B,h[:,8*(k//2)+4:8*(k//2)+8])
                pp=dict(**lab(j,n),model=tags20[k],alpha_roundtrip=alpha.hex(),alpha_local=pd.read_csv(SH/'centers.csv').alpha.iloc[j].hex(),
                        B_roundtrip=bits(B,h[:,4*k+4:4*k+8]),B_default=bits(action(M,b)*default.alpha.iloc[j],B),max_delta=abs(action(M,b)*(alpha-default.alpha.iloc[j])).max())
                precision.append(pp)
    return dict(C=(cc,sc),N=(nn,a0))
def outputs(j,n,team,k,raw,bg):
    y,M,D=raw
    assert same(y[0],base[j]) and same(M[0],np.eye(4)) and mag(D[0]-v0[j])<1e-14
    assert np.isfinite(M).all()and np.isfinite(D).all()
    relz=y-bg[:,:2].mean(1)
    r,p=relz[:,:2],relz[:,2:]
    inv=2/mag(r)-mag(p)**2/mu
    e2=(1-mag(r)*inv)**2+np.sum(r*p,axis=1)**2*inv/mu
    dist=.5*mag(bg[:,0,:2]-bg[:,1,:2])*inv
    ang=r[:,0]*p[:,1]-r[:,1]*p[:,0]
    assert ang.min()>0 and inv.min()>.2 and e2.max()<=.44**2 and dist.max()<=.21
    sym=np.linalg.norm(M.transpose(0,2,1)@J@M-J,axis=(1,2));cond=np.linalg.cond(M)
    a,b=ab(M,j);D2=M@v0[j]
    err=mag(D-D2)
    gu.append(dict(**lab(j,n),team=team,model=tags20[k],steps=20*n,valid_end=1740,old_exact=k!=1,emax=np.sqrt(e2.max()),sep=dist.max(),
                   amin=1/inv.max(),amax=1/inv.min(),hmin=ang.min(),col_rel=(err/mag(D)).max(),col_1740=err[-1]/mag(D[-1]),sym=sym.max(),sym1740=sym[-1],
                   cond=cond.max(),cond1740=cond[-1],minD=mag(D).min()))
    rr,pp=r/units[0],p/units[2]
    phase=np.column_stack([pp,-rr/mag(rr)[:,None]**3]);phase/=mag(phase)[:,None]
    return a,b,D,D2,phase,y,M
def gkey(window):return {'full':'full_5120','late':'late_1735_1740'}.get(window,window)
def contrib(u0,u1,w):
    a,b=size(u0),size(u1);fac=(np.log1p((b-a)/a)/(b-a) if b!=a else 1/a)
    return inner(u0+u1,w)*fac/(a+b)
def decomp(end,S,tag):
    A0,B0=end[0][:2];A1,B1=end[2][:2]
    delta=np.log(size(A1)/size(B1))-np.log(size(A0)/size(B0))
    for r in (0,1):
        terms=[];extra={};vecerr=[]
        for channel,x,y,index in [('A',A0,A1,0),('B',B0,B1,1)]:
            E,P1=S[:,r,index,0],S[:,r,index,1]
            val=np.array([contrib(x,y,z)for z in (E,P1)])
            terms.append(val)
            error=size((E+P1)-(y-x))/max(size(x),size(y));vecerr.append(error)
            extra.update({channel+'_E':val[0],channel+'_P':val[1],channel+'_vr':error,channel+'_E_rms':rms(E),channel+'_P_rms':rms(P1),
                          channel+'_vec_cancel':1-size(y-x)/(size(E)+size(P1)) if size(E)+size(P1)>1e-12 else np.nan})
        E,P1=terms[0]-terms[1];sc=abs(E+P1-delta)
        cand='small'if abs(delta)<.001 else ('P'if abs(P1)>=2*abs(E)and delta*P1>0 else('E'if abs(E)>=2*abs(P1)and delta*E>0 else 'mixed'))
        split.append(dict(**tag,r=r,E=E,P=P1,dq=delta,**extra,err=sc,good=sc<=1e-4 and max(vecerr)<=1e-4,
              opposite=E*P1<0,cancel_pct=100*(1-abs(E+P1)/(abs(E)+abs(P1))) if abs(E)+abs(P1)>1e-12 else np.nan,candidate=cand))
def run():
    bg=bg256()
    for j in range(4):
        raw={n:load_native(j,n)for n in grids};bundle={}
        for n,team,k in product(grids,'CN',range(3)):
            bundle[n,team,k]=outputs(j,n,team,k,raw[n][team][0][k],bg)
        for n,(win,sl)in product(grids,windows.items()):
            for team in 'CN':
                tag=dict(**lab(j,n),window=win,team=team);q=[];a_len=[];b_len=[];end={}
                for k in range(3):
                    vals=tuple(x[sl] for x in bundle[n,team,k]);end[k]=vals
                    a,b,D,Mv,f,y,M=vals
                    der=bundle[128000,team,k][2][sl]
                    A=size(a);B=size(b);q.append(np.log(A/B));a_len.append(A);b_len.append(B)
                    phase=lambda z:np.sum(np.sum(z*f,axis=1)**2)/size(z)**2
                    rho=size(a+b)/(A+B)
                    chk=min(A,B,rms(D))>1e-12 and rel(D,der)<=.1 and rel(Mv,D)<=.01
                    geo.append(dict(**tag,model=tags20[k],A=rms(a),B=rms(b),q=q[k],G=rms(D),rho=rho,near=rho<=.02,
                         T=phase(a),N=phase(b),phase=min(phase(a),phase(b))>=.9,offset=np.degrees(2*np.arcsin(min(1,size(a/A+b/B)/2))),
                         floor=abs(np.tanh(q[k]/2)),share=(A-B)**2/size(a+b)**2,colerr=rel(Mv,D),griderr=rel(D,der),colabs=rms(Mv-D),gridabs=rms(D-der),qual=chk))
                dq=q[2]-q[0];mid=q[1]-.5*(q[2]+q[0])
                strength.append(dict(**tag,q0=q[0],half=q[1],q1=q[2],dq=dq,mid=mid,relative=abs(mid/dq)if dq!=0 else np.nan,
                     progress=(q[1]-q[0])/dq if dq!=0 else np.nan,between=min(q[0],q[2])<q[1]<max(q[0],q[2]),
                     dlnA=np.log(a_len[2]/a_len[0]),dlnB=np.log(b_len[2]/b_len[0]),ratioG=size(end[2][2])/size(end[0][2]),base_shift=rms((end[2][5]-end[0][5])/units)))
                decomp(end,raw[n][team][1][sl],tag)
            for k in range(3):
                a,b=[bundle[n,team,k]for team in 'CN']
                comp.append(dict(**lab(j,n),model=tags20[k],window=win,absD=rms(a[2][sl]-b[2][sl]),relD=rel(b[2][sl],a[2][sl]),
                    ptD=(mag(b[2][sl]-a[2][sl])/mag(a[2][sl])).max(),relM=rel(b[6][sl],a[6][sl]),maxState=mag((b[5][sl]-a[5][sl])/units).max(),
                    relA=rel(b[0][sl],a[0][sl]),relB=rel(b[1][sl],a[1][sl])))
    qa=save('B2_checks',gu);save('alpha',precision);g=save('B2_geometry',geo);s=save('B2_strength',strength);p=save('B2_split',split)
    key=['center','n','window','model']
    gg=pd.DataFrame(comp).set_index(key)
    x,y=[g[g.team==tm].set_index(key)for tm in 'CN']
    assert (g.qual).all()
    for a in ['q','rho','G','T','N','offset']:gg['dif_'+a]=(x[a]-y[a]).abs()
    gg['near_same']=x.near==y.near;gg['phase_same']=x.phase==y.phase
    gg=gg.reset_index();gg.to_csv('B2_matches.csv',index=False)
    st=[]
    for (j,team,w),sub in p.groupby(['center','team','window']):
        out=dict(**meta(j),team=team,window=w);both=[];qual=True
        for r in (0,1):
            a,b=sub[sub.r==r].sort_values('n').to_dict('records');both.append(b['candidate'])
            off=sum(abs(b[x]-a[x])>max(.0001,.10*abs(b[x])) for x in ('E','P'))
            qual=qual and off==0 and a['candidate']==b['candidate']and a['good'] and b['good']
            out.update({f'{k}{r}':b[k]for k in ['E','P','cancel_pct','candidate']})
            out.update({f'grid{r}':max(abs(a[f]-b[f])for f in ('E','P'))})
        st.append(dict(**out,switchE=out['E0']*out['E1']<0,switchP=out['P0']*out['P1']<0,decision='unresolved'if not qual else(both[0]if both[0]==both[1]else 'path-dependent')))
    vs=save('B2_verdict',st)
    for d in [qa,gg,gg[gg.window.isin(['late','1740'])],p[p.window.isin(['late','1740'])]]:
        print(len(d),d.max(numeric_only=True).filter(['col_rel','cond','sym','relD','ptD','relM','maxState','dif_G','dif_q','dif_rho','A_vr','B_vr','err']).to_dict())
    print('mismatched',(~gg.near_same).sum(),(~gg.phase_same).sum())
    print(vs.groupby(['team','decision']).size())
    print(vs[(vs.team=='N')&vs.window.isin(['1740','late','full','1730'])][['center','window','cancel_pct0','cancel_pct1','switchE','decision']].to_string(index=False))
if __name__=='__main__':
    gu=[];geo=[];strength=[];comp=[];split=[];precision=[]
    run()
