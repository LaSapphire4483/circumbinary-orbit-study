"""Match window pairs, thresholds and controls, retaining signed and unresolved cases."""
import pandas as pd,numpy as np
from pathlib import Path
rd=lambda x:pd.read_csv(x+'.csv',float_precision='round_trip')
def put(k,t):
    x=pd.DataFrame(t);x.to_csv(k+'.csv',index=False);return x
def primary(x):return x[(x.kind=='carry')&x.window.isin(['1740','late'])]
def resolved(d,e):return np.isfinite(d+e) and d*e>0 and abs(e)>max(1.e-6,5*abs(d-e))
def tags(k):return dict(id=k[0],arm=k[1],window=k[2])
def windows():
    g=rd('observations')
    out=[];votes=[];brackets=[]
    for k,f in g.groupby(['id','arm','window']):
        if len(f)!=4:continue
        pair={}
        for kind in ['carry','fixed']:
            a,b=list(f[f.kind==kind].sort_values('n').itertuples())
            if not (a.valid and b.valid):continue
            same=a.near==b.near and a.phase_ok==b.phase_ok
            pair[kind]=dict(near=b.near,valid=same and resolved(a.rho-.02,b.rho-.02),rho=b.rho,G=b.G,alpha=b.alpha)
        if len(pair)!=2:continue
        a=pair['carry'];b=pair['fixed']
        out.append(dict(**tags(k),center=f.iloc[0].center,phase=f.iloc[0].phase,alpha=a['alpha'],fixed_alpha=b['alpha'],rho=a['rho'],fixed_rho=b['rho'],
                        G=a['G'],fixed_G=b['G'],near=a['near'],fixed_near=b['near'],valid=a['valid']and b['valid'],flip=a['near']!=b['near']))
    out=put('directions',out)
    h=rd('phase');m=rd('comparisons');q=rd('contrasts')
    def test(win,test,wins,complete):
        votes.append(dict(window=win,test=test,confirmations=int(wins),full_coverage=complete,
               result='pass'if wins else('fail'if complete else 'unresolved')))
    for win in ['late','1740']:
        a=out[(out.window==win)&(out.phase!='ref')]
        test(win,'V',sum(a.valid&a.flip),len(a)==36 and a.valid.all())
        b=h[(h.window==win)&(h.kind=='carry')&(h.n==128000)&(~h.phase.str.startswith('mS'))]
        test(win,'F_large',sum((b.flag_change|b.delta_sign_change)&b.valid),len(b)==8 and b.valid.all())
        c=m[(m.window==win)&(m.kind=='carry')&(m.metric=='dq')&(m.comparison=='same_phi10')]
        test(win,'F_matched',sum(c.valid&c.resolved&(abs(c.x96)>.01)&(abs(c.x128)>.01)),len(c)==4 and c.valid.all())
    print(put('aggregate',votes).to_string(index=False))
    for k,f in rd('intervals').groupby(['id','window','kind','lo','hi']):
        p,q1=list(f.sort_values('n').itertuples())
        tag=dict(id=k[0],window=k[1],kind=k[2],lo=k[3],hi=k[4]);d=k[4]-k[3]
        bracket='unresolved' if not (p.valid and q1.valid and p.bracket==q1.bracket) else ('crossing'if q1.bracket else 'none')
        def label(a,b):return ('+' if b>0 else '-') if p.valid and q1.valid and resolved(d*a,d*b) else '?'
        brackets.append(dict(**tag,status=bracket,qdir=label(p.qSlope,q1.qSlope),rdir=label(p.rhoSlope,q1.rhoSlope),slope_q=q1.qSlope,slope_rho=q1.rhoSlope))
    intervals=put('brackets',brackets)
    report=primary(rd('votes'))
    print(report.groupby(['test','score']).size().to_string())
    print('Coverage',len(g),len(out))
    print('Threshold brackets',primary(intervals).query('status=="crossing"').to_string(index=False))
    print('Quality',rd('quality').max(numeric_only=True).filter(['colmax','cond','sym']).to_dict())
    print('Across steps',g.groupby('kind')[['grid','col','sumerr']].max())
    # The first resolved signed step of the timing interaction, or censoring.
    events=[]
    for (id,kind,field),d in q[q.label.isin(['q_I','rho_I'])].groupby(['id','kind','label']):
        d=d[d.window.str.isnumeric()].sort_values('window')
        yes=d[d.resolved]
        events.append(dict(id=id,kind=kind,field=field,observed_through=d.window.max(),first=next(iter(yes.window),''),num=len(yes),last=list(yes.window)[-1]if len(yes)else ''))
    put('interaction_times',events)
    # Present all three observable changes under either sign of the offset and both preparations.
    detail=[]
    for (k,kind,n),d in h.groupby(['window','kind','n']):
        for x in d.itertuples():
            for label,key in [('positive-minus-negative',x.id[:-1]+'-' if x.id.endswith('+')else ''),('same-angle',f'j{x.center}_w'+x.id[-1] if x.phase.startswith('mL')else '')]:
                other=d[d.id==key]
                if other.empty:continue
                b=other.iloc[0]
                for obs in ['delta_q','Cq','rho0','rhohalf','rho1','G0','Ghalf','G1']:
                    detail.append(dict(window=k,kind=kind,n=n,id=x.id,other=key,contrast=label,field=obs,valid=x.valid and b.valid,difference=getattr(x,obs)-b[obs]))
    put('phase_pairs',detail)
if __name__=='__main__':windows()
