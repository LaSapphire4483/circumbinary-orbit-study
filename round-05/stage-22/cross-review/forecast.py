"""Reconstruct both sides' forecasts from their own archived zero-shift matrices, never from fresh M."""
from oldcheck import *
import hashlib,subprocess
def forecasting():
    cf=read(CD/'forecast.csv').set_index(['id','window','n'])
    nf=read(ND/'b2_frozen_forecast.csv').set_index(['id','window'])
    nr=read(ND/'b2_forecast_eval.csv').set_index(['id','window','metric'])
    ce=read(CD/'heldout.csv').set_index(['id','window','metric'])
    seeds=read(Path(os.environ['E'])/'starts.csv')
    cases=[];losses=[]
    for side in 'CN':
        result=read(WD/side/'contrast.csv').set_index(['id','window','mode'])
        for center in [1,3]:
            ref=f'j{center}_ref';z,normal,t,v=get(ref)
            old={(n,arm):readraw(side,ref,n,arm)[1]for n in [96000,128000]for arm in ['r00','r32']}
            def pred(n,w,h):
                def one(a):
                    M=old[n,a][W[w]]; A=(M@t)*math.sqrt(1-h*h);B=(M@normal)*h
                    Y=A+B;g=np.linalg.norm(Y);return g/(np.linalg.norm(A)+np.linalg.norm(B)),g/math.sqrt(len(Y))
                r0,g0=one('r00');r1,g1=one('r32')
                return dict(rho0=r0,rho1=r1,G0=g0,G1=g1,drho=r1-r0,dG=(g1-g0)/(g1+g0))
            for r in seeds[seeds.center==center].itertuples():
                fresh=0<abs(r.tick)<4
                if side=='C' and not fresh:continue
                for w in ['1740','late','1730','full']:
                    k=(r.id,w);frozen={};base={}
                    for n in [96000,128000]:
                        frozen[n]=pred(n,w,float.fromhex(r.beta_hex))
                        base[n]=pred(n,w,float.fromhex(r.alpha_hex))
                        for key,value in frozen[n].items():
                            released=cf.loc[k+(n,),key] if side=='C' else nf.loc[k,'pred_'+('normG'if key=='dG'else key)+'_'+str(n//1000)]
                            losses.append(dict(side=side,id=r.id,w=w,n=n,metric=key,diff=value-released))
                    measured=result.loc[k+('F',)]
                    for key,label in [('drho','sr'),('dG','sg')]:
                        p=sig(frozen[96000][key],frozen[128000][key]);b=sig(base[96000][key],base[128000][key])
                        y=measured[label]
                        high=frozen[128000][key];actual=measured[key]
                        if side=='N':
                            nc='normG' if key=='dG' else 'drho';m=nr.loc[k+(nc,)]
                            assert (p,b,y)==(m.pred_sign,m.baseline_sign,m.obs_F_sign)
                            assert p==nf.loc[k,'pred_'+nc+'_sign'] and b==nf.loc[k,'baseline_'+nc+'_sign']
                        else:
                            m=ce.loc[k+(key,)]; assert (p,b,y)==(m.pred_sign,m.base_sign,m.actual_sign)
                        cases.append(dict(team=side,id=r.id,tick=r.tick,history=r.history,fresh=fresh,window=w,metric=key,forecast=high,base=base[128000][key],observed=actual,sign=y,predict=p,baseline=b,hit=int(y*p==1),miss=int(y*p==-1),unresolved=int(y*p==0),baseline_hit=int(y*b==1),absolute=abs(high-actual),base_abs=abs(base[128000][key]-actual)))
    g=save('B_frozen_check',losses);print('max differences to frozen',g.groupby(['side','metric'])['diff'].agg(lambda x:x.abs().max()))
    assert g['diff'].abs().max()<1e-9
    f=save('B_forecasts',cases);v=f[f.fresh]
    q=v.groupby(['team','history','window','metric']).agg(points=('hit','size'),hits=('hit','sum'),reversed=('miss','sum'),unresolved=('unresolved','sum'),base=('baseline_hit','sum'),MAE=('absolute','mean'),baseMAE=('base_abs','mean')).reset_index()
    save('B_forecast_scores',q);print(q[(q.team=='N')&q.window.isin(['1740','late'])].to_string(index=False))
    for k,t in v.groupby(['id','window','metric']):
        assert len(t)==2 and t[['predict','sign','baseline']].drop_duplicates().shape[0]==1
if __name__=='__main__':forecasting()
