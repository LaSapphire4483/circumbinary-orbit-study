from controls import *
def calc():
    rd=lambda k:read(k+'.csv')
    flags=rd('flags');c=rd('contrast');h=rd('heldout');roots=rd('boundaries')
    loc=c.set_index(['id','window','mode']);ff=flags.set_index(['id','window','mode','remove'])
    bb=roots.set_index(['id','window','mode','metric'])
    rows=[];tests=[];pairs=[];asym=[]
    def put(w,label,passed,stat):
        tests.append(dict(window=w,prediction=label,status=('open'if passed is None else 'pass'if passed else 'fail'),observed=str(stat)))
    def judge(w,label,v,required=6,one=False):
        val=True if ((one and 1 in v) or (not one and sum(x==1 for x in v)==required))else None if (len(v)<required or None in v)and (one or 0 not in v)else False
        put(w,label,val,str(sum(x==1 for x in v))+'/'+str(required)+' known '+str(sum(x is not None for x in v)))
    for w in ('1740','late','1730','full'):
        points={}
        for key,row in spec.items():
            if (key,w,'F')not in loc.index:continue
            a,b=ab(key)
            val=lambda x:x/np.sqrt(1-x*x)
            t,u,j,f=[loc.loc[key,w,m]for m in 'TWJF']
            def result(*signs,expect):
                return int(expect) if all(signs) else None
            z=dict(id=key,i=int(row['tick']),center=int(row['center']),window=w,s_beta=val(b)/val(a),fresh=not row['old_id'])
            for field,short in [('sr','rho'),('sg','gain')]:
                A,B,C,D=[v[field]for v in (t,u,j,f)]
                z[short+'_flip']=result(A,D,expect=A!=D)
                z[short+'_weight']=result(A,B,C,D,expect=A==C and B==D)
                z[short+'_other']=result(A,B,C,D,expect=A==B and C==D)
                for m,v in zip('TWJF',(A,B,C,D)):z[short+m]=v
                z[short+'_reproduce']=result(A,B,C,D,expect=A==1 and B==-1 and C==1 and D==-1)
            base='j'+row['center']+'_z0'
            s0=loc.loc[base,w,'T'].sr
            current=[ff.loc[key,w,'T',h].side for h in (0,1)]+[t.sr]
            ref=[ff.loc[base,w,'T',h].side for h in (0,1)]+[s0]
            z['change_vs0']=int(current!=ref)if all(current+ref)else None
            R=bb.loc[key,w,'T','rho'];G=bb.loc[key,w,'T','gain']
            z['R1']=R.s1;z['G1']=G.s1;z['G2']=G.s2
            z['Rsingle']=int(R.nroots==1)if R.resolved else None
            if R.resolved and G.resolved and R.nroots==1:
                gaps=[min([abs(s-Rr)for s in gl if np.isfinite(s)]+[np.inf]) for gl,Rr in [([G.s1,G.s2],R.s1),([G.s1_96,G.s2_96],R.s1_96)]]
                z['separate']=int(min(gaps)>.01)if (min(gaps)>.01 or max(gaps)<=.01)else None
            else:z['separate']=None
            points[key]=z;rows.append(z)
            if z['i']>0:
                for m in 'TWJF':
                    for val in ['dq','drho','dG','deltaG']:
                        plus=loc.loc[key,w,m];minus=loc.loc[key.replace('_p','_m'),w,m]
                        v=plus[val]-minus[val];t0=plus[val+'96']-minus[val+'96']
                        asym.append(dict(**{k:z[k]for k in ['id','center','window','i']},mode=m,metric=val,diff=v,diff96=t0,sign=sig(t0,v)))
        for var in ('rho','gain'):
            put(w,'R_'+var,points['j3_m4'][var+'_reproduce'],'j3_m4')
            judge(w,'W_negative_'+var,[z[var+'_flip']for z in points.values()if z['fresh'] and z['center']==3 and z['i']<0],3,True)
            judge(w,'W_all_'+var,[z[var+'_weight']for z in points.values()if z['fresh'] and z['center']==3])
        for j in [1,3]:
            for met in ['drho','dG']:
                a=h[(h.window==w)&(h.center==j)&(h.metric==met)]
                hit=int(a.hit.sum());unresolved=6-len(a)+a.unresolved.sum()
                passed=hit>=5 if j==3 else hit<=4
                if hit<5 and hit+unresolved>=5:passed=None
                put(w,f'P_{j}_{met}',passed,f'{hit}/6 open={unresolved} baseline={a.basehit.sum()}/6')
        judge(w,'S_rho',[z['Rsingle']for z in points.values()if z['fresh'] and z['center']==3])
        judge(w,'S_separate',[z['separate']for z in points.values()if z['fresh'] and z['center']==3],one=True)
        judge(w,'D_change',[z['change_vs0']for z in points.values()if z['fresh'] and z['center']==1],one=True)
    save('point_tests',rows);save('asymmetry',asym)
    print(save('votes',tests).query("window in ['1740','late']").to_string(index=False))
if __name__=='__main__':calc()
