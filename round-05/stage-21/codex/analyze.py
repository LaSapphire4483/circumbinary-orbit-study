"""Frozen observables, timing, direction controls, finite differences and prediction scores."""
from run import *
import math
from itertools import groupby
J=np.kron([[0.,1.],[-1.,0.]],np.eye(2))
statgrid=['r00','r01','r04','r08','r16','r24','r32']
W={str(k):slice((k-1720)*256,(k-1720)*256+1)for k in range(1720,1741)}
W.update(late=slice(3841,5121),full=slice(1,5121))
def length(a):return np.linalg.norm(a.ravel())
def rms(a):return length(a)/np.sqrt(len(a))
def frac(x,y):return length(x-y)/max(1e-300,length(y))
def gate(a,b):return np.isfinite(a+b) and a*b>0 and abs(b)>max(1e-6,5*abs(b-a))
def load(job):
    if int(job['allow_s20_reuse']):x=historic(job)[0]
    else:
        with np.load('raw/'+job['run']+'.npz')as z:
            x=z['samples'];assert same(z['start'],first(job['id'])) and z['job']==job['run'] and z['complete']==1720+len(x)
    assert sha(x.tobytes())==jobs[job['run']].sample_hash
    return np.concatenate([first(job['id'])[None],x.reshape(-1,6,4)])
def analyze():
    values=[];qa=[];equal=[];den=bg256()[:,:2].mean(1)
    for (name,arm),grp in groupby(sorted(tasks,key=lambda a:(a['id'],a['arm'],int(a['n']))),key=lambda a:(a['id'],a['arm'])):
        jobs2=list(grp);r=specs[name];z,n,t,v=starts21[name]
        alpha=float.fromhex(r.alpha_hex)
        d0=starts21['j%d_ref'%r.center][3]
        y=[load(a)for a in jobs2];limit=min(map(len,y))
        for row,raw in zip(jobs2,y):
            tag=dict(id=name,center=r.center,history=r.history,provider=r.provider,phase=r.phase,n=int(row['n']),arm=arm)
            if arm in ('early','late'):
                other=dict(row);other['arm']='r32'if arm=='early' else 'r00'
                truth=historic(other)[0][:10].reshape(-1,6,4)
                a=raw[1:2561]
                equal.append(dict(**tag,npoints=len(a),exact=same(truth[:len(a)],a),complete=len(a)==2560))
                assert equal[-1]['exact']
            M=(raw[:,1:5]/units).transpose(0,2,1);D=raw[:,5]/units
            assert same(M[0],np.eye(4))
            jdef=np.linalg.norm(M.transpose(0,2,1)@J@M-J,axis=(1,2));cond=np.linalg.cond(M)
            x=(raw[:,0]-den[:len(raw)])/units
            tangent=np.concatenate([x[:,2:],-x[:,:2]/norm(x[:,:2])[:,None]**3],axis=1)
            tangent/=norm(tangent)[:,None]
            qa.append(dict(**tag,stop=1720+(len(raw)-1)//256,common=1720+(limit-1)//256,
                        colmax=(norm(M@v-D)/np.maximum(norm(D),1e-300)).max(),sym=jdef.max(),cond=cond.max(),mind=norm(D).min()))
            for kind in ['carry','fixed']:
                if kind=='carry':
                    a=M@t*np.sqrt(1-alpha*alpha);b=M@n*alpha;d=D;target=v
                    dref=y[1][:,5]/units
                else:
                    a=M@(d0-(d0@n)*n);b=M@n*(d0@n);d=M@d0;target=d0
                    dref=(y[1][:,1:5]/units).transpose(0,2,1)@d0
                for k,sl in W.items():
                    if sl.stop>limit:continue
                    A1=a[sl];B1=b[sl];C1=d[sl];Z=dref[sl];T=tangent[sl]
                    la,lb,ld=map(length,[A1,B1,C1]);minlen=min(la,lb,ld,length(Z))
                    if minlen<=1.e-12:
                        values.append(dict(**tag,kind=kind,window=k,valid=False,why='small'));continue
                    phase=lambda a:np.sum(np.sum(T*a,axis=1)**2)/length(a)**2
                    ta,tb=phase(A1),phase(B1);q=np.log(la/lb);rho=length(A1+B1)/(la+lb)
                    dev=2*np.arcsin(min(1,length(A1/la+B1/lb)/2));ql=np.tanh(q/2)**2;qd=(1-ql)*np.sin(dev/2)**2
                    clos=frac(A1+B1,C1);chk=frac(M[sl]@target,C1) if kind=='carry'else clos
                    err=frac(C1,Z)
                    assert abs(ql+qd-rho**2)<1e-13
                    values.append(dict(**tag,kind=kind,window=k,alpha=target@n,la=rms(A1),lb=rms(B1),G=rms(C1),q=q,rho=rho,near=rho<=.02,
                        phaseA=ta,phaseB=tb,phase_ok=min(ta,tb)>=.9,dev=np.degrees(dev),length_sq=ql,angle_sq=qd,
                        col=chk,colabs=rms(M[sl]@target-C1),sumerr=clos,grid=err,gridabs=rms(C1-Z),valid=chk<=.01 and err<=.10,why=''))
    save('quality',qa);save('prefix',equal)
    v=save('observations',values)
    dat={}
    for (name,arm,k,kind),f in v.groupby(['id','arm','window','kind']):
        al,be=f.sort_values('n').to_dict('records')
        ok=al['valid'] and be['valid'] and al['near']==be['near'] and al['phase_ok']==be['phase_ok']
        dat[name,arm,k,kind]=(al,be,ok)
    return dat
def akey(name,k,kind):
    r=specs[name]
    return dict(id=name,center=r.center,history=r.history,phase=r.phase,window=k,kind=kind)
def decisions(db):
    strength=[];pulse=[];shifts=[];steps=[];contrasts=[];votes=[];chords=[];comp=[]
    def signed(label,tag,x,ok):
        val=gate(*x)if ok else False
        contrasts.append(dict(**tag,label=label,x96=x[0],x128=x[1],valid=ok,resolved=val,sign=int(np.sign(x[1]))if val else 0))
        return val
    def vote(tag,label,ok,passed):
        if tag['window']in ['late','1740']:votes.append(dict(**tag,test=label,score=('pass'if passed else 'fail')if ok else 'unresolved'))
    for k,kind in product(W,['carry','fixed']):
        byid={}
        for name,r in specs.items():
            tag=akey(name,k,kind);ref=r.phase=='ref'
            armset=statgrid if ref else ['r00','r16','r32']
            if not all((name,a,k,kind)in db for a in armset):continue
            data=[db[name,a,k,kind] for a in armset]
            good=all(z[2] for z in data)
            def get(field):return np.array([[d[l][field]for d in data]for l in [0,1]])
            Q,R1,G,LA,LB=map(get,['q','rho','G','la','lb'])
            p=np.array([int(a[1:])/32 for a in armset])
            mid=armset.index('r16')
            def chord(z):return z[:,mid]-.5*(z[:,0]+z[:,-1])
            def part(z):
                mean=.5*(z[:,0]+z[:,-1])
                return np.log(z[:,mid]/mean),np.log(mean/np.sqrt(z[:,0]*z[:,-1]))
            xa,ya=part(LA);xb,yb=part(LB)
            dyn=xa-xb;trans=ya-yb;Cq=chord(Q);dq=Q[:,-1]-Q[:,0]
            assert np.max(abs(Cq-dyn-trans))<1e-12
            dirq=signed('delta_q',tag,dq,good);curv=signed('Cq',tag,Cq,good)
            signed('delta_rho',tag,R1[:,-1]-R1[:,0],good)
            signed('Crho',tag,chord(R1),good)
            near=R1[:,[0,mid,-1]]<=.02
            reliable=good and all(gate(*a)for a in (R1-.02).T)
            byid[name]=dict(dq=dq,Cq=Cq,rho=R1[:,[0,mid,-1]],G=G[:,[0,mid,-1]],good=good,near=near,qual=reliable,dirq=dirq,curv=curv)
            residual=Q-Q[:,0:1]-dq[:,None]*p[None,:]
            for l,n in enumerate([96000,128000]):
                strength.append(dict(**tag,n=n,valid=good,dq=dq[l],Cq=Cq[l],Ca=chord(np.log(LA))[l],Cb=chord(np.log(LB))[l],Xa=xa[l],Xb=xb[l],Ya=ya[l],Yb=yb[l],
                           length=dyn[l],logterm=trans[l],peak_lambda=p[np.argmax(abs(residual[l]))],ratio=G[l,-1]/G[l,0],seq=''.join('1'if x else '0' for x in near[l])))
                if not ref:continue
                for j in range(len(p)):
                    chords.append(dict(**tag,n=n,lam=p[j],q=Q[l,j],linear=Q[l,j]-residual[l,j],residual=residual[l,j],rho=R1[l,j],exact02=R1[l,j]==.02))
                for j in range(len(p)-1):
                    delta=p[j+1]-p[j]
                    steps.append(dict(**tag,n=n,lo=p[j],hi=p[j+1],valid=good,qSlope=np.diff(Q[l])[j]/delta,rhoSlope=np.diff(R1[l])[j]/delta,
                               bracket=(R1[l,j]-.02)*(R1[l,j+1]-.02)<0,direction=int(np.sign(np.diff(R1[l])[j]))))
            if ref:
                for j,xx in enumerate(np.diff(Q).T):
                    dgood=signed('inc_q_'+str(j),tag,xx,good)
                    if kind=='carry':vote(tag,'S_q_step_'+str(j),dgood,xx[1]>0)
                for j,xx in enumerate(np.diff(R1).T):signed('inc_rho_'+str(j),tag,xx,good)
                for label,xx in [('q',Q),('loga',np.log(LA)),('logb',np.log(LB))]:
                    for j,dd in enumerate(np.diff(xx[:,[0,3,4,5,6]],n=2).T):signed('second_'+label+str(j),tag,dd,good)
                for j in range(1,6):signed('chord_'+str(j),tag,residual[:,j],good)
                if kind=='carry':
                    if r.history=='N96':
                        vote(tag,'S_by_eighth',reliable,(R1[:,0]<=.02).all() and (R1[:,2]>.02).all())
                        vote(tag,'S_1_32_inside',reliable,(R1[:,1]<=.02).all())
                        vote(tag,'K_Cq_positive',curv,Cq[1]>0)
                        vote(tag,'K_lengths',curv and gate(*dyn) and gate(*(dyn-2*abs(trans))),np.all(dyn>2*abs(trans)))
                        vote(tag,'K_max_residual',good and curv and np.argmax(abs(residual[0]))==np.argmax(abs(residual[1])),p[np.argmax(abs(residual[1]))] in [.25,.5])
                    else:vote(tag,'S_C128_inside',reliable,(R1<=.02).all())
            if ref and r.center in (1,3)and all((name,a,k,kind)in db for a in ['early','late']):
                arms2=[db[name,a,k,kind]for a in ['r00','early','late','r32']];ok=all(a[2]for a in arms2)
                for f in ['q','la','lb','rho','G']:
                    x=np.array([[a[l][f]for a in arms2]for l in (0,1)])
                    if f in ('la','lb'):x=np.log(x)
                    e,l,z=[x[:,a]-x[:,0]for a in [1,2,3]];I=z-e-l
                    for tag2,xx in [('early',e),('late',l),('I',I)]:signed(f+'_'+tag2,tag,xx,ok)
                    for ni,n in enumerate([96000,128000]):
                        pulse.append(dict(**tag,n=n,field=f,valid=ok,early=e[ni],late=l[ni],full=z[ni],interaction=I[ni],
                                   early_per=e[ni]/10,late_per=l[ni]/9.5,relative=abs(I[ni]/z[ni]) if abs(z[ni])>1e-12 else np.nan))
                    if kind=='carry'and f=='q':
                        vote(tag,'T_early',ok and gate(*(abs(e)-abs(l))),abs(e[1])>abs(l[1]))
                        vote(tag,'T_tenth',ok and gate(*z)and gate(*(abs(I)-.1*abs(z))), (abs(I[1])>=.1*abs(z[1]))==(r.history=='N96'))
        for name,r in specs.items():
            if r.phase=='ref'or name not in byid:continue
            base=f'j{r.center}_ref';u=byid[name];v=byid.get(base)
            if not v:continue
            tag=akey(name,k,kind);good=u['good']and v['good']
            for attr in ['dq','Cq']:
                signed('vs0_'+attr,tag,u[attr]-v[attr],good)
            if r.phase.startswith('mS') and r.history=='N96'and kind=='carry':
                vote(tag,'F_small_signed',u['dirq']and u['curv'],u['dq'][1]>0 and u['Cq'][1]>0)
                vote(tag,'F_small_flags',u['qual']and v['qual'],np.array_equal(u['near'],v['near']))
            for l,n in enumerate([96000,128000]):
                shifts.append(dict(**tag,n=n,valid=good,delta_q=u['dq'][l],Cq=u['Cq'][l],dq_diff=u['dq'][l]-v['dq'][l],Cq_diff=u['Cq'][l]-v['Cq'][l],
                    rho0=u['rho'][l,0],rhohalf=u['rho'][l,1],rho1=u['rho'][l,2],G0=u['G'][l,0],Ghalf=u['G'][l,1],G1=u['G'][l,2],
                    delta_sign_change=u['dirq']and v['dirq']and u['dq'][l]*v['dq'][l]<0,flag_change=u['qual']and v['qual']and not np.array_equal(u['near'][l],v['near'][l])))
            checks=[]
            if name.endswith('+'):checks.append(('plus_minus',name[:-1]+'-'))
            if r.phase.startswith('mL'):checks.append(('same_phi10',f'j{r.center}_w'+name[-1]))
            for label,name2 in checks:
                if name2 not in byid:continue
                a2=byid[name2];ok=u['good']and a2['good']
                for attr in ['dq','Cq']:
                    z=u[attr]-a2[attr];resolved=signed(label+'_'+attr,tag,z,ok)
                    comp.append(dict(**tag,other=name2,comparison=label,metric=attr,x96=z[0],x128=z[1],resolved=resolved,valid=ok))
    for label,x in [('curvature',strength),('timing',pulse),('phase',shifts),('intervals',steps),('chords',chords),('contrasts',contrasts),('comparisons',comp),('votes',votes)]:save(label,x)
    print('Derived',len(strength),len(pulse),len(shifts),len(contrasts),'paired tests',flush=True)
if __name__=='__main__':
    jobs={r.run:r for r in read('runs.csv').itertuples()}
    assert len(jobs)==136
    decisions(analyze())
