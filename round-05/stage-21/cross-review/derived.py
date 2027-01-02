"""Only compare conditions with two passing grids per implementation. No inference from failed cells."""
from compare import *
grid=[(u,n)for u in 'CN'for n in (96000,128000)]
db={(r.id,r.arm,r.frame,r.window,r.team,r.n):r for r in g.itertuples()}
valid={(r.id,r.arm,r.frame,r.window)for r in read('B_pairs.csv').itertuples()if r.status=='ok'}
tags=['r00','r01','r04','r08','r16','r24','r32'];xs=np.array([0,1,4,8,16,24,32])/32
three=[tags[k] for k in [0,4,6]]
def getv(i,a,f,w,metric):
    assert (i,a,f,w)in valid
    return np.array([getattr(db[i,a,f,w,team,n],metric)for team,n in grid])
def val(i,arm,f,w,metric):
    if metric in ('ln_a1','ln_b1'):return np.log(getv(i,arm,f,w,'la'if metric=='ln_a1'else'lb'))
    return getv(i,arm,f,w,'G'if metric=='G_D'else metric)
def test(x):
    a,b,c,d=x
    def sig(p,q):return cutoff(p,q)
    l,r=sig(a,b),sig(c,d)
    return dict(C96=a,C128=b,N96=c,N128=d,Csign=l,Nsign=r,match=l==r,common=bool(l and l==r),gap=d-b,absmax=max(abs(c-a),abs(d-b)))
def mid(x):return x[1]-.5*(x[0]+x[2])
strength=[];timing=[];diag=[];phase=[];br=[];sec=[];di=[];diffs=[];memory={}
for w in W:
    for j in range(4):
        i=f'j{j}_ref';a=dict(id=i,window=w)
        def by(k):return np.array([val(i,arm,'carry',w,k)for arm in tags])
        for k in ['q','rho','ln_a1','ln_b1','G_D']:
            vals=by(k);v=vals[[0,3,4,5,6]]
            for ix,d in enumerate(np.diff(vals,axis=0)):
                gap=xs[ix+1]-xs[ix]
                sec.append(dict(**a,metric=k,measure='slope',x=xs[ix],hi=xs[ix+1],**test(d/gap),increment_ok=test(d)['common']))
            for ix,d in enumerate(np.diff(v,n=2,axis=0)):
                sec.append(dict(**a,metric=k,measure='d2',x=(ix+1)/4,**test(d)))
            for ix in range(1,6):
                e=vals[ix]-vals[0]-xs[ix]*(vals[-1]-vals[0])
                sec.append(dict(**a,metric=k,measure='chord',x=xs[ix],**test(e)))
            m=mid(vals[[0,4,6]])
            if k=='rho':
                for low,b in enumerate(vals[:-1]):
                    r=vals[low+1];u=(b-.02)*(r-.02)<0
                    br.append(dict(**a,lo=xs[low],hi=xs[low+1],C_left=b[1],N_left=b[3],C_right=r[1],N_right=r[3],cross_all=u.all(),cross_any=u.any(),
                                   exact=np.any((b==.02)|(r==.02)),resolved=test(b-.02)['common']and test(r-.02)['common']))
            if k=='q':
                residues=vals-vals[:1]-xs[:,None]*(vals[-1:]-vals[:1]);loc=np.argmax(abs(residues),axis=0)
                strength.append(dict(**a,metric='delta_q',**test(vals[-1]-vals[0])))
                strength.append(dict(**a,metric='peak_lambda',**test(xs[loc])))
                strength.append(dict(**a,metric='peak_resid',**test(residues[loc,np.arange(4)])))
            strength.append(dict(**a,metric='C_'+k,**test(m)))
            if j in [1,3]:
                e,l=[val(i,x,'carry',w,k)-vals[0] for x in ('early','late')]
                full=vals[-1]-vals[0]
                for fld,z in [('early',e),('late',l),('full',full),('I',full-e-l),('full_minus_early',full-e),('full_minus_late',full-l)]:
                    timing.append(dict(**a,metric=k,contrast=fld,**test(z)))
        def decomp(k):
            l,h,r=by(k)[[0,4,6]];arith=(l+r)*.5
            return np.log(h/arith),np.log(arith/np.sqrt(l*r))
        x,y=np.subtract(decomp('la'),decomp('lb'));q=mid(by('q')[[0,4,6]])
        assert abs(q-x-y).max()<1e-12
        for name,m in [('X',x),('Y',y)]:strength.append(dict(**a,metric=name,**test(m)))
        if abs(q).min()>1e-12:strength.append(dict(**a,metric='share',**test(x/q)))
    for i in starts:
        if i[1]not in '13':continue
        for f in ['carry','fixed']:
            if not all((i,arm,f,w)in valid for arm in three):continue
            vals={}
            for k in ['q','rho','G']:
                v=np.array([val(i,arm,f,w,k)for arm in three])
                for name,e in zip(('0','05','1'),v):vals[k+name]=e
                vals['d'+k]=v[2]-v[0];vals['C'+k]=mid(v)
            memory[i,f,w]=vals
            for name,z in vals.items():phase.append(dict(id=i,frame=f,window=w,metric=name,**test(z)))
        for arm in three:
            if not all((i,arm,f,w)in valid for f in ['carry','fixed']):continue
            x,y=[val(i,arm,f,w,'rho')for f in ['carry','fixed']]
            u=(x<=.02)!=(y<=.02)
            di.append(dict(id=i,arm=arm,window=w,C=x[1],N=x[3],Cfixed=y[1],Nfixed=y[3],disagree=u.any()and not u.all(),flip=u.all(),signed=test(x-.02)['common']and test(y-.02)['common']))
for (i,f,w),v in memory.items():
    links=[('baseline',i[:2]+'_ref',f)]if not i.endswith('ref') else []
    if i.endswith('+'):links.append(('positive_negative',i[:-1]+'-',f))
    if 'mL'in i:links.append(('same_phi',i[:2]+'_w'+i[-1],f))
    if f=='carry':links.append(('fixed',i,'fixed'))
    for lab,j,h in links:
        if (j,h,w)not in memory:continue
        b=memory[j,h,w]
        for name,z in v.items():
            c=b[name];k,l=test(z),test(c)
            diffs.append(dict(id=i,frame=f,window=w,metric=name,other=j,paired=lab,opposite=k['common']and l['common']and k['Csign']!=l['Csign'],**test(z-c)))
for name,data in [('response',strength),('time',timing),('brackets',br),('derivatives',sec),('phase',phase),('sensitivity',diffs),('direction',di)]:
    df=put('B_'+name,data)
    a=df[df.window.isin(['late','1740'])]
    print(name,len(df),len(a), sum(~a.match) if 'match'in a else '—')
    if name=='response':
        print(a.pivot(index=['id','window'],columns='metric',values='N128')[['C_q','X','Y','share','peak_lambda']].to_string())
    if name=='time':
        print(a.query("metric=='q' and contrast=='I'")[['id','window','C128','N128']].to_string(index=False))
    if name=='direction':
        print(a.query("signed and flip")[['id','arm','window','C','N','Cfixed','Nfixed']].to_string(index=False))
    if name=='sensitivity':
        s=a.query("paired=='same_phi' and frame=='carry' and metric=='dq'")
        print(s[['id','window','C128','N128','common']].to_string(index=False))
        print('opposed',a.query("paired=='fixed' and metric in ['dq','Cq'] and opposite")[['window','id','metric']].to_dict('records'))
