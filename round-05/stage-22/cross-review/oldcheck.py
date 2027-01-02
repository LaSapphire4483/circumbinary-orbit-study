"""Post-seal A and B2. Called from historical.sh with verified Stage 21 raw reader."""
from pathlib import Path
import sys,os
sys.path.insert(0,os.environ['V'])
import raw
from raw import read,save,pd,np,Path,math,readraw,W,starts,get
N22=Path(os.environ['NEON22']);ND=N22/'data'; WD=Path(os.environ['W']);CD=Path(os.environ['C']);V=Path(os.environ['V'])
def sig(l,h):return int(np.sign(h)) if (l*h>0 and abs(h)>max(1.e-6,5*abs(l-h)))else 0
def partA():
    a=read(WD/'old/B_raw.csv');a=a[a.arm.isin(['r00','r16','r32'])].copy()
    a['direction']=a.frame.map({'carry':'T','fixed':'F'})
    b=read(ND/'a1_rescore_all.csv');b.team=b.team.str[0]
    fields=['team','id','n','arm','direction','window']
    m=a.merge(b,on=fields,suffixes=['','_N'],how='outer',indicator=True,validate='1:1')
    print('A overlap',m._merge.value_counts().to_dict())
    assert not (m._merge=='right_only').any()
    omissions=m[m._merge=='left_only']
    assert set(omissions.id).issubset({'j1_w-'})
    print('omissions',omissions.groupby(['team','n','arm']).size().to_dict())
    save('A_missing_windows',omissions[fields+['rho','q','G']])
    stats=[]
    for group,sub in m[m._merge=='both'].groupby(['team','valid']):
        for left,right in [('rho','rho_N'),('G','G_N'),('la','la_N'),('lb','lb_N'),('q','q_N'),('pA','phaseA'),('pB','phaseB'),('dev','delta_deg')]:
            gap=(sub[left]-sub[right]).abs(); stats.append(dict(team=group[0],eligible=group[1],metric=left,rows=len(gap),compared=gap.count(),max_absolute=gap.max(),scaled=(gap/sub[left].abs().clip(lower=1)).max()))
    print(save('A_agreement',stats).query('eligible').groupby('metric').scaled.max().to_dict())
    out=[]
    q=read(WD/'old/B_quality.csv').set_index(['team','id','arm','n'])
    dist=read(WD/'old/B_distances.csv').set_index(['comparison','id','arm','window'])
    for r in read(ND/'a1_2pct_crossings.csv').itertuples():
        team=r.team[0];k=(team,r.id,r.arm,r.window)
        d=m[(m.team==team)&(m.id==r.id)&(m.arm==r.arm)&(m.window==r.window)]
        ok=len(d)==4 and dist.loc[k,'Drel']<=.1 and d.col.max()<=.01
        if ok:
            g=d.pivot(index='n',columns='direction',values='rho')
            t=sig(*(g['T']-.02));f=sig(*(g['F']-.02))
            assert t*f!=0
            change=t*f<0;rt,rf=g['T'][128000],g['F'][128000]
            assert max(abs(rt-r.rho_T_128),abs(rf-r.rho_F_128))<1e-7
        else:change=False;rt=rf=np.nan
        assert int(ok)==r.eligible and int(change)==r.crossed_2pct
        out.append(dict(team=team,id=r.id,arm=r.arm,window=r.window,usable=ok,T=rt,F=rf,change=change))
    print(save('A_crossings',out).groupby(['team','window'])[['usable','change']].sum())
    x=read(ND/'a2_j3ms_minus_4dir.csv');tt=[]
    z,n,t,v=get('j3_mS-');orig=get('j3_ref')[-1];alpha=float.fromhex(starts['j3_mS-'].alpha_hex);beta=orig@n;u=orig-beta*n;u/=np.linalg.norm(u)
    for (team,nstep,arm),g in x.groupby(['team','n','arm']):
        y,M,D=readraw(team[0],'j3_mS-',nstep,arm)
        for r in g.itertuples():
            k=W[r.window]; h=alpha if r.direction in 'TJ' else beta;A=(M[k]@(t if r.direction in 'TW' else u))*math.sqrt(1-h*h);B=h*(M[k]@n)
            la,lb,G=[np.linalg.norm(a)/math.sqrt(len(a))for a in [A,B,A+B]]
            rho=G/(la+lb);q=math.log(la/lb)
            tt.append(dict(team=team[0],n=nstep,arm=arm,window=r.window,mode=r.direction,q=q,rho=rho,G=G,diffq=q-r.q,diffr=rho-r.rho,diffG=(G-r.G)/G))
    df=save('A_four',tt);print('A2 (M vs published)',df[['diffq','diffr','diffG']].abs().max().to_dict())
    print(df.query('team=="N" and n==128000 and window=="late"').pivot(index='mode',columns='arm',values='rho'))
    print('weight factor',beta/alpha,'q shift',math.log(alpha/beta)+.5*math.log((1-beta*beta)/(1-alpha*alpha)))
if __name__=='__main__':partA()
