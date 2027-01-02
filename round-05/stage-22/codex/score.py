"""Shared observation and eligibility conventions. No fitted phase parameters."""
from controls import *
import math
gridn=[96000,128000]
labels='TWJF'
def score():
    db=jobs22(); metrics=[]; diagnostic=[]
    sym=np.kron([[0.,1.],[-1.,0.]],np.eye(2))
    bg=bg256();assert same(bg[::256],anchors)
    for key,row in spec.items():
        a,b=ab(key);z,n,t,u,*directions=point(key)
        for arm in (0,1):
            data={k:records(db[key,arm,k])for k in gridn}
            for k,(state,mm,direct) in data.items():
                tag=dict(id=key,center=int(row['center']),i=int(row['tick']),remove=arm,n=k)
                loc=state-bg[:len(mm),:2].mean(1)
                x=loc[:,:2];v=loc[:,2:]
                hu=x[:,0]*v[:,1]-x[:,1]*v[:,0]
                rr=norm(x);aa=1./(2/rr-norm(v)**2/mu)
                ecc=np.sqrt(np.maximum(0,1-hu**2/(mu*aa)))
                assert aa.min()>0 and aa.max()<5 and hu.min()>0 and ecc.max()<.44000001
                ph=np.c_[v/units[2],-x/.3/norm(x/.3)[:,None]**3];ph/=norm(ph)[:,None]
                cond=np.linalg.cond(mm)
                defect=np.linalg.norm(mm.transpose(0,2,1)@sym@mm-sym,axis=(1,2))
                de=norm(direct-np.einsum('kij,lj->kli',mm,directions))/np.maximum(1e-80,norm(direct))
                diagnostic.append(dict(**tag,condition=cond.max(),sym=defect.max(),colmax=de.max(),max_e=ecc.max(),min_h=hu.min(),until=1720+(len(mm)-1)//256))
                M=mm.astype(np.longdouble)
                V=M@n
                for tagd,vec,tan,h,which,l in zip(labels,directions,[t,t,u,u],[a,b,a,b],'ttuu',range(4)):
                    U=M@tan;D=direct[:,l];mv=M@vec
                    A=np.sqrt(1-np.longdouble(h)**2)*U;B=V*h
                    for w,sl in windows.items():
                        if sl.stop>len(mm):continue
                        f,g,d=A[sl],B[sl],D[sl];cnt=np.sqrt(len(f))
                        mag=lambda s:np.sqrt(np.sum(s*s,dtype=np.longdouble))/cnt
                        la,lb,G=mag(f),mag(g),mag(d)
                        um=mag(U[sl]);vm=mag(V[sl])
                        assert min(la,lb,G)>1e-12
                        eta=mag(f/la+g/lb)/2
                        phase=lambda y,np0:np.mean(np.sum(y*ph[sl],axis=1)**2)/np0**2
                        rho=mag(f+g)/(la+lb)
                        q=np.log(la/lb);term=np.tanh(q/2)**2
                        assert abs(rho**2-term-(1-term)*eta**2)<1e-13
                        ref=data[128000][2][sl,l];lo=data[96000][2][sl,l]
                        both=len(ref)==len(lo)==len(d)
                        vals=dict(la=la,lb=lb,U=um,V=vm,eta=eta,q=q,rho=rho,rD=G/(la+lb),G=G,gM=mag(mv[sl]),dev=2*np.arcsin(min(1.,eta))*180/np.pi,projA=phase(f,la),projB=phase(g,lb),length_sq=term,angle_sq=(1-term)*eta**2,col=mag(mv[sl]-d)/G,closure=mag(f+g-d)/G,grid=rel(lo,ref)if both else np.nan,absolute=rms(lo-ref)if both else np.nan)
                        metrics.append(dict(**tag,window=w,mode=tagd,tangent=which,**{s:float(vv)for s,vv in vals.items()}))
    return save('observations',metrics),save('quality',diagnostic)
def combine(g):
    lookup={(r.id,r.window,r.mode,r.n,r.remove):r for r in g.itertuples()}
    contrasts=[];factor=[];flags=[]
    for key,spec0 in spec.items():
        meta=dict(id=key,center=int(spec0['center']),i=int(spec0['tick']),fresh=not spec0['old_id'])
        for w in windows:
            allm={}
            for mode in labels:
                if not all((key,w,mode,k,h) in lookup for k in gridn for h in (0,1)):continue
                cells=[[lookup[key,w,mode,k,h]for h in (0,1)]for k in gridn]
                valid=True
                for h in (0,1):
                    a,b=(row[h]for row in cells)
                    passed=bool(max(a.col,b.col)<=.01 and b.grid<=.10)
                    valid &= passed
                    near=sig(a.rho-.02,b.rho-.02);test=sig(a.rD-.02,b.rD-.02)
                    flags.append(dict(**meta,window=w,mode=mode,remove=h,valid=passed,rho=b.rho,direct=b.rD,G=b.G,q=b.q,grid=b.grid,col=b.col,side=near if passed and near==test else 0))
                result=[]
                for a,b in cells:
                    result.append(dict(dq=b.q-a.q,drho=b.rho-a.rho,drD=b.rD-a.rD,deltaG=b.G-a.G,dG=(b.G-a.G)/(b.G+a.G),dGM=(b.gM-a.gM)/(b.gM+a.gM)))
                allm[mode]=(result,valid)
                c,d=result
                signs={tag:sig(c[tag],d[tag]) if valid else 0 for tag in c}
                st=int(signs['drho']) if signs['drho']==signs['drD'] else 0
                gt=int(signs['dG']) if signs['dG']==signs['dGM'] else 0
                contrasts.append(dict(**meta,window=w,mode=mode,valid=valid,**d,**{tag+'96':c[tag]for tag in c},sq=signs['dq'],sr=st,sg=gt,direct_sign=signs['drD'],gain_matrix_sign=signs['dGM']))
            if len(allm)!=4:continue
            for metric in ['dq','drho','deltaG','dG']:
                vals=np.array([[a[metric] for a in allm[m][0]]for m in labels])
                T,W,J,F=vals
                ok=all(u[1] for u in allm.values())
                results=dict(w1=W-T,w2=F-J,t1=J-T,t2=F-W,I=F-J-W+T,net=F-T)
                factor.append(dict(**meta,window=w,metric=metric,valid=ok,**{p:x[1] for p,x in results.items()},**{p+'96':x[0] for p,x in results.items()},**{p+'sign':sig(*x) if ok else 0 for p,x in results.items()}))
    save('flags',flags);save('factorial',factor);return save('contrast',contrasts)
def forecast(g):
    prior=read('forecast.csv');out=[]
    d=g.set_index(['id','window','mode'])
    for (key,w),v in prior.groupby(['id','window']):
        if (key,w,'F')not in d.index:continue
        s=d.loc[key,w,'F'];base=d.loc['j'+str(s.center)+'_z0',w,'T']
        for col,flag in [('drho','sr'),('dG','sg')]:
            p,q=v.sort_values('n')[col];pred=sig(p,q);actual=s[flag]
            out.append(dict(id=key,i=s.i,center=s.center,window=w,metric=col,pred=q,actual=s[col],error=q-s[col],baseline=base[col],base_err=base[col]-s[col],pred_sign=pred,actual_sign=actual,base_sign=base[flag],hit=int(actual!=0 and pred==actual),opposite=int(pred*actual<0),unresolved=int(pred*actual==0),basehit=int(actual!=0 and base[flag]==actual)))
    return save('heldout',out)
if __name__=='__main__':
    a,b=score()
    print('observations',len(a),'trajectories',len(b))
    print('maxima',b[['condition','sym','colmax']].max().to_dict())
    c=combine(a)
    f=forecast(c)
    print(f.groupby(['center','window','metric'])[['hit','opposite','unresolved','basehit']].sum())
