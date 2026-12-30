"""Read only the frozen raw arrays. Planned and realized offset vectors stay separate."""
from engine import *
from functools import lru_cache
J=np.kron([[0.,1.],[-1.,0.]],np.eye(2))
grids=(96000,128000)
windows={**{str(e):slice((e-1720)*256,(e-1720)*256+1)for e in range(1720,1741)},
         'early':slice(1,1281),'late':slice(3841,5121),'all':slice(1,5121)}
modelnames=['Y','Yminus10','K']
def keys():
    for j in range(4):
        for model in modelnames:
            for n in ((0,) if model=='K'else grids):yield j,n,model
def length(x):return np.linalg.norm(x.ravel())
def rms(x):return length(x)/np.sqrt(len(x))
def opp(x,y):return length(x-y)/length(y)
def dot(x,y):return np.sum(x*y)
def ident(j,n,m):return dict(**meta(j),n=n,model=m)
def lever(j):return centres.iloc[j].alpha/np.sqrt(1-centres.iloc[j].alpha**2)
def fit(T,N):return -dot(T,N)/dot(N,N)
def signed(v):return np.sign(v).astype(int)
def paired(a,b):return np.max(np.abs(a-b))
def action(M,v):return M@v
def geom(T,N,D,flow,W,alpha):
    r=np.sqrt(1-alpha*alpha)
    A=r*T;B=alpha*N;obs=A+B;L,H=length(A),length(B)
    rel=length(obs)/(L+H)
    u=A/L;v=B/H
    defect=length(u+v);angle=180-np.degrees(2*np.arcsin(min(1.,defect/2)))
    mag=(L-H)**2;orient=L*H*defect**2
    sv=np.linalg.svd(np.stack([T.ravel(),N.ravel()],axis=1),compute_uv=False)
    def phase(t):return np.sum(np.sum(t*flow,axis=1)**2)/dot(t,t)
    def phcoef(t):return np.sum(t*flow,axis=1)
    return dict(G=rms(D),A=rms(A),B=rms(B),A_minus_B=(L-H)/np.sqrt(len(A)),angle=angle,rho=rel,
        length_share=mag/(mag+orient),orientation_share=orient/(orient+mag),identity_rel=abs((mag+orient)/dot(obs,obs)-1),
        phase_T=phase(T),phase_N=phase(N),phase_direct=phase(D),phase_sign=dot(phcoef(A),phcoef(B))/L/H,
        sigma_hi=sv[0]/np.sqrt(len(T)),sigma_lo=sv[1]/np.sqrt(len(T)),sv_ratio=sv[1]/sv[0],
        flip_ratio=length(A-B)/length(D),turn_ratio=length(r*W+B)/length(D),flat_ratio=length(T)/length(D),c_local=fit(T,N),
        relative_sum=opp(obs,D),abs_sum=rms(obs-D),residual_floor=min(rms(A),rms(B),rms(T),rms(N),rms(D)))
def episodes(vals,step):
    mask=vals<=.02;changes=np.diff(np.r_[False,mask,False].astype(int))
    return [(i,j-1,1720+i/step,1720+(j-1)/step) for i,j in zip(np.flatnonzero(changes==1),np.flatnonzero(changes==-1))]
def trough(raw,meta,rate):
    y=raw[::(len(raw)-1)//(2*rate)];assert len(y)==rate*2+1
    g=norm(y);i=int(np.argmin(g))
    dips=np.where((g[1:-1]<g[:-2])&(g[1:-1]<=g[2:]))[0]+1
    secondary=sorted((g[q],q)for q in dips if q!=i)
    return dict(**meta,points=rate,time=1729+i/rate,Gmin=g[i],left=1729+max(0,i-1)/rate,right=1729+min(len(g)-1,i+1)/rate,
            Gleft=g[i-1]if i else np.nan,Gright=g[i+1]if i<len(g)-1 else np.nan,censored=i in [0,len(g)-1],
            troughs=len(dips),second_min=secondary[0][0]if secondary else np.nan,second_time=1729+secondary[0][1]/rate if secondary else np.nan)
@lru_cache(None)
def old(j,n,direction):
    label='base' if direction=='base' else direction+str(j)
    with np.load(U/f'codex/data/{label}_{n}.npz')as f:
        assert (f['stats'][:,:,0]==n).all()and not f['stats'][:,:,1].any() and not bool(f['timeout'])
        ids=f['rows'].copy();edges=f['edges'];dense=f['dense']
        assert same(edges[1:],dense[:,-1]) and same(edges[0],starts[ids])
        return {ix:np.vstack([edges[0,h],dense[:,:,h].reshape(-1,4)])for h,ix in enumerate(ids)}
def loadall():
    bg=bg256();cm=bg[:,:2].mean(1)
    frame={};diags=[];dips=[];events=[];stack=[];traj={}
    for j,n,model in keys():
        key=j,n,model;k=ident(*key);a=centres.iloc[j];audit={}
        if model=='K':
            x=control(j,np.arange(5121)/256)
            y=x[:,0];energy,mom=elements(y)
            audit.update(denergy=abs(energy/energy[0]-1).max(),dmom=abs(mom/mom[0]-1).max())
        else:
            with np.load('raw/'+tags[key]+'.npz')as f:
                assert f['n']==n and f['model']==model and f['center']==j and not f['timeout'] and f['stopped']==1740
                assert same(f['initial'],initial(j)) and f['blocks'].tolist()==[hashes[i]for i in range(1720,1740)]
                st=f['stats'];assert st.shape==(20,6) and (st[:,4]==n).all()
                assert st[:,0].max()<=.44**2 and st[:,1].max()<=.21**2 and st[:,2].min()>0 and st[:,3].max()<5
                audit.update(steps=int(st[:,4].sum()),min_a=st[:,2].min(),max_a=st[:,3].max(),max_e=np.sqrt(st[:,0].max()),max_rho_binary=np.sqrt(st[:,1].max()),elapsed=st[:,5].sum())
                x=np.concatenate([f['initial'][None],f['samples'].reshape(-1,6,4)])
                if model=='Y':
                    arch=old(j,n,'base')[33*j]
                    audit.update(exact=same(x[:,0],arch),maxgap=norm((x[:,0]-arch)/units).max())
                    assert audit['maxgap']<1e-7
                    if j>=2:
                        fine=np.concatenate([x[2304:2305],f['extra'].reshape(-1,6,4)])
                        assert len(fine)==12801 and same(fine[::25],x[2304:2817])
                        high=fine[:,5]/units;fineM=(fine[:,1:5,:]/units).transpose(0,2,1)
                        assert np.isfinite(fine).all()
                        for rate in [64,256,1280,6400]:
                            r=trough(high,dict(**k,kind='direct column',power=0),rate)
                            mi=round((r['time']-1729)*6400)
                            r['check']=opp(fineM[mi]@v0[j],high[mi])
                            r['at1730']=norm(high[6400]);dips.append(r)
                else:assert f['extra'].size==0
            y=x[:,0]-cm
        assert x.shape==(5121,6,4) and np.isfinite(x).all()
        M=(x[:,1:5,:]/units).transpose(0,2,1)
        assert np.array_equal(M[0],np.eye(4))
        D=x[:,5]/units;mv=M@v0[j];d=norm(D-mv);g=norm(D)
        svals=np.linalg.svd(M,compute_uv=False)
        sym=np.linalg.norm(M.transpose(0,2,1)@J@M-J,axis=(1,2))
        audit.update(max_column_abs=d.max(),max_column_rel=(d/g).max(),max_sym=sym.max(),end_sym=sym[-1],
                max_scaled_sym=(sym/svals[:,0]**2).max(),max_cond=(svals[:,0]/svals[:,-1]).max(),end_cond=svals[-1,0]/svals[-1,-1])
        T,N,W=[M@vec(a,p) for p in ('t','n','w')]
        t0=np.sqrt(1-a.alpha**2);ratio=norm(t0*T+a.alpha*N)/(t0*norm(T)+abs(a.alpha)*norm(N))
        intervals=episodes(ratio,256)
        for num,(i,ii,beg,stop)in enumerate(intervals):
            events.append(dict(**k,index=num,enter=beg,last=stop,exit=stop+1/256 if ii<5120 else np.nan,
                           count=ii-i+1,minrho=ratio[i:ii+1].min(),at=1720+(i+ratio[i:ii+1].argmin())/256,
                           censored=ii==5120))
        audit.update(episodes=len(intervals),first=intervals[0][2]if intervals else np.nan,span=max([en-be for _,__,be,en in intervals],default=0),
                    fraction=np.mean(ratio[1:]<=.02),min_rho=ratio.min(),min_at=1720+ratio.argmin()/256)
        diags.append(dict(**k,**audit))
        z=y/units;r=z[:,:2];flow=np.column_stack([z[:,2:],-r/norm(r)[:,None]**3]);flow/=norm(flow)[:,None]
        frame[key]=(M,D,T,N,W,flow)
        traj[key]=z
        for tag,sl in windows.items():
            res=geom(T[sl],N[sl],D[sl],flow[sl],W[sl],a.alpha)
            stack.append(dict(**k,window=tag,**res,check=opp(mv[sl],D[sl]),check_abs=rms(mv[sl]-D[sl]),
                max_sym=sym[sl].max(),max_condition=(svals[sl,0]/svals[sl,-1]).max()))
    save('validation',diags);save('episodes',events)
    return frame,traj,dips,pd.DataFrame(stack)

def augment(frame,traj,m):
    extra=[];pairs_out=[];tr=[];qual={}
    for row in m.itertuples():
        j,n,model,w=row.center,row.n,row.model,row.window
        sl=windows[w];k=j,n,model
        if n==0:gap=0.;abs_gap=0.;traj_gap=0.;pair_col=row.check
        else:
            small=frame[j,96000,model];large=frame[j,128000,model]
            gap=opp(small[1][sl],large[1][sl])
            abs_gap=rms(small[1][sl]-large[1][sl])
            pair_col=max(opp(f[0][sl]@v0[j],f[1][sl])for f in (small,large))
            traj_gap=rms(traj[j,96000,model][sl]-traj[j,128000,model][sl])
        passed=bool(gap<=.1 and pair_col<=.01 and row.residual_floor>1e-12 and np.isfinite(row.max_condition))
        qual[j,n,model,w]=passed
        extra.append(dict(grid_rel=gap,grid_abs=abs_gap,nominal_gap=traj_gap,numeric=passed))
    m=pd.concat([m,pd.DataFrame(extra)],axis=1)
    for k in keys():
        j,n,model=k;M,D,T,N,W,flow=frame[k]
        early=windows['early'];late=windows['late']
        c0=lever(j);c1=fit(T[early],N[early]);c2=fit(T[late],N[late])
        def val(c,region=late):return rms(T[region]+c*N[region])
        tr0=frame[j,n,'Y'] if n else frame[k]
        tc=fit(tr0[2][early],tr0[3][early])
        den=val(0)
        tr.append(dict(**ident(*k),c0=c0,c_early=c1,c_late=c2,cY=tc,weight_rel=abs(c1/c0-1),c_fit_over_zero=val(c1)/den,
                    actual_over_zero=val(c0)/den,flip_over_zero=val(-c0)/den,min_over_zero=val(c2)/den,yweight_over_zero=val(tc)/den,
                    early_fit_rms=val(c1,early),late_fit_rms=val(c1),late_zero=den,late_min=val(c2),late_actual=val(c0),late_flip=val(-c0),late_yweight=val(tc),
                    eligible=qual[j,n,model,'early'] and qual[j,n,model,'late']and den>1e-12 and rms(N[early])>1e-12))
        if model!='Y':continue
        alt=frame[j,n,'Yminus10']
        for tag,s in windows.items():
            def rho(f):
                a=f[2][s];b=f[3][s]*c0
                return length(a+b)/(length(a)+length(b))
            pairs_out.append(dict(**ident(*k),window=tag,delta_state=rms(traj[j,n,'Yminus10'][s]-traj[k][s]),
                rel_mapping=opp(alt[0][s],M[s]),rel_direct=opp(alt[1][s],D[s]),
                ratio=rms(alt[1][s])/rms(D[s]),rho_Y=rho(frame[k]),rho_alt=rho(alt),change_rho=rho(alt)-rho(frame[k]),
                eligible=qual[j,n,'Y',tag]and qual[j,n,'Yminus10',tag]))
    save('metrics',m);return m,save('transfer',tr),save('intervention',pairs_out)

def remeasure(frame,dips):
    previous=read(U/'codex/gains.csv').query("model=='Y' and direction=='direct'").set_index(['center','n','power','t'])
    cmp=[];all_dir=[]
    for j,n in product(range(4),grids):
        key=j,n,'Y';M,D=frame[key][:2]
        baseline=old(j,n,'base')
        gap=(baseline[j//2*66]-baseline[j//2*66+33])/units
        initial_len=norm(gap[0])
        actual=gap/initial_len
        if j>=2:
            for rate in (64,256):
                dips.append(trough(actual[2304:2817],dict(**ident(*key),kind='actual',power=0),rate))
        ref=baseline[j*33]
        for row in pairs[pairs.center==j].itertuples():
            eps=row.power
            name=row.direction
            model=old(j,n,name)
            x=model[row.plus//32];y=model[row.minus//32]
            delta=(x-y)/units;h=norm(delta[0]);assert abs(h-row.step)<1.e-18
            vec_target=vec(row,'v');real=delta[0]/h
            R=delta/h;unit=M@real;goal=M@vec_target
            mid=((x-ref)+(y-ref))/units
            for tag in ('1730','1740','all','late'):
                s=windows[tag]
                all_dir.append(dict(**ident(*key),power=eps,direction=name,window=tag,G_finite=rms(R[s]),G_planned=rms(goal[s]),G_rounded=rms(unit[s]),
                  vector_rounding=opp(unit[s],goal[s]),vector_remainder=opp(R[s],unit[s]),abs_remainder=rms(R[s]-unit[s]),
                  mid=rms(mid[s])/rms(delta[s]),signal=norm(delta[s]).min()))
            if name!='direct':continue
            ses=dict(**ident(*key),power=eps)
            if j>=2:
                for rate in (64,256):dips.append(trough(R[2304:2817],dict(**ses,kind='finite'),rate))
            for tag,s in windows.items():
                vals=dict(**ses,window=tag,h=h,dir_error=norm(real-vec_target),G_D=rms(D[s]),G_Mv=rms(goal[s]),G_real=rms(unit[s]),G_finite=rms(R[s]),
                          G_gap=rms(actual[s]),abs_rounding=rms(unit[s]-goal[s]),rel_rounding=opp(unit[s],goal[s]),abs_remainder=rms(R[s]-unit[s]),
                          rel_remainder=opp(R[s],unit[s]),E_column=opp(D[s],actual[s]),E_finite=opp(R[s],actual[s]),mid_ratio=rms(mid[s])/rms(delta[s]),
                          min_signal=norm(delta[s]).min())
                if tag not in ['late','early']:
                    oldg=previous.loc[j,n,eps,0 if tag=='all'else int(tag)]
                    assert abs(vals['G_finite']-oldg.G)<1e-9 and abs(vals['mid_ratio']-oldg.mid)<1e-7
                cmp.append(vals)
    def gates(df,group,mid,sig):
        for _,p1 in df.groupby(group):
            assert len(p1)==4
            k=p1.G_finite.max()/p1.G_finite.min()
            df.loc[p1.index,'spread']=k
            df.loc[p1.index,'old_gate']=bool(p1[mid].max()<=.1 and p1[sig].min()>1e-12 and k<=1.1)
        return df
    save('finite',gates(pd.DataFrame(cmp),['center','window'],'mid_ratio','min_signal'))
    save('directions',gates(pd.DataFrame(all_dir),['center','window','direction'],'mid','signal'))
    return save('troughs',dips)

def adjudicate(m,tr,ab,dip):
    votes=[]
    def vote(label,win,j,model,criterion,pred,v1,v2=None,eligible=True):
        v2=v1 if v2 is None else v2
        verdict='unresolved' if not (eligible and np.isfinite([v1,v2]).all()) or bool(pred(v1))!=bool(pred(v2)) else ('yes' if pred(v1)else'no')
        votes.append(dict(test=label,window=win,center=j,model=model,criterion=criterion,low_grid=v1,high_grid=v2,valid_inputs=eligible,result=verdict))
    for j in [2,3]:
        t=dip.query("center==@j and kind=='direct column' and points==6400").sort_values('n')
        a,b=tuple(t.itertuples())
        ok=not t.censored.any()and t.check.max()<=.01 and abs(a.time-b.time)<=1/256 and b.Gmin>1e-12 and abs(a.Gmin/b.Gmin-1)<=.1
        vote('trough','local',j,'Y','G<.01',lambda x:x<.01,a.Gmin,b.Gmin,ok)
        vote('timing','local',j,'Y','distance from 1730 <= .25',lambda x:x<=.25,abs(a.time-1730),abs(b.time-1730),ok)
        if j==2:
            p=m.query("center==@j and model=='Y' and window=='1730'").sort_values('n')
            vote('weak1730','1730',j,'Y','G<.01',lambda x:x<.01,*p.G,eligible=p.numeric.all())
    for (j,model,win),group in m[m.window.isin(['1740','late','1730','all'])].groupby(['center','model','window']):
        p=group.sort_values('n');ok=p.numeric.all()
        def row(label,description,fn,arr):vote(label,win,j,model,description,fn,*arr,eligible=ok)
        if model=='K':
            row('K_non_cancel','rho>.02',lambda q:q>.02,p.rho)
        else:
            row('cancel','rho<=.02',lambda q:q<=.02,p.rho)
            row('sv','s2/s1<=.01',lambda q:q<=.01,p.sv_ratio)
            row('phase','both >=.90',lambda q:q>=.90,np.minimum(p.phase_T,p.phase_N))
            row('length','length share>=.90',lambda q:q>=.90,p.length_share)
            row('flip','flip/direct>=2',lambda q:q>=2,p.flip_ratio)
            row('turn','turn/direct>=2',lambda q:q>=2,p.turn_ratio)
    for (j,model),group in tr.groupby(['center','model']):
        p=group.sort_values('n');ok=bool(p.eligible.all())
        vote('transfer','late',j,model,'fit/zero<=.05',lambda q:q<=.05,*p.c_fit_over_zero,eligible=ok)
        vote('weight','early',j,model,'|c*/c0-1|<=.05',lambda q:q<=.05,*p.weight_rel,eligible=ok)
        if model=='Yminus10':
            vote('transfer_fails','late',j,'paired','Y fit on alternate>.05',lambda q:q>.05,*p.yweight_over_zero,eligible=ok and tr.query("center==@j and model=='Y'").eligible.all())
    for (j,win),g in ab[ab.window.isin(['1740','late','1730','all'])].groupby(['center','window']):
        p=g.sort_values('n')
        ok=bool(p.eligible.all())
        valid=ok and (p.rho_Y<=.02).nunique()==1 and (p.rho_alt<=.02).nunique()==1
        vote('loss','%s'%win,j,'paired','near Y only',bool,*((p.rho_Y<=.02)&(p.rho_alt>.02)).astype(int),eligible=valid)
        outcome=np.where(p.ratio>=2,1,np.where(p.ratio<=.5,-1,0))
        vote('large_switch',win,j,'paired','ratio>=2 or <=.5',lambda q:q>=2 or q<=.5,*p.ratio,eligible=ok and len(set(outcome))==1)
    votes=save('votes',votes)
    result=[]
    for (label,window,model),g in votes.groupby(['test','window','model']):
        n=int((g.result=='yes').sum());f=int((g.result=='no').sum());u=len(g)-n-f
        exists=(label in ('large_switch','loss','transfer_fails'))
        verdict=('supported'if n else 'unresolved' if u else 'refuted')if exists else ('refuted'if f else 'unresolved' if u else 'supported')
        if model=='Yminus10' or (window in ['all','1730'] and label!='weak1730') or (model=='K' and label!='K_non_cancel'):verdict='diagnostic'
        result.append(dict(test=label,window=window,model=model,mode='any'if exists else'all',yes=n,no=f,unresolved=u,verdict=verdict))
    save('verdict',result)
if __name__=='__main__':
    subprocess.run(['sha256sum','--quiet','-c','raw.sha256'],check=True)
    frame,traj,dips,m=loadall()
    m,tr,ab=augment(frame,traj,m)
    dip=remeasure(frame,dips)
    adjudicate(m,tr,ab,dip)
    print('Scored',len(m),'model windows and edges,',len(tr),'time splits,',len(dip),'trough summaries')
