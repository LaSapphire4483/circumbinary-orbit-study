from core import *
from analyze import mark
pairs={1:(.75,.875),6:(.5,.625),9:(.125,.25)}
if __name__=='__main__':
    t=time.monotonic();jobs=[]
    for ph,(lo,hi) in pairs.items():
        spec=[[0,1-w,0,20] for w in [0,lo,hi,1]]
        jobs.append((ph,1230,1500,128000,4,spec,f'check/p{ph}.npz',t+229))
    if '--run' in sys.argv:
        assert not any(Path(job[6]).exists() for job in jobs)
        with get_context('fork').Pool(3) as pool:pool.map(integrate,jobs,chunksize=1)
    a=pd.DataFrame([r for job in jobs for r in score(job[6])]);a.to_csv('check/events.csv',index=False)
    cases=[]
    for ph,r in a.groupby('phase'):
        s=r.set_index('slot')
        for mode in ['raw','smooth']:
            for i,j in [(3,0),(3,1),(3,2),(1,2)]:
                cut=min(s.cut[i],s.cut[j])-(0 if mode=='raw' else H*.5)
                typ,v=contrast(s[mode][i],s[mode][j],cut)
                cases.append(dict(phase=ph,mode=mode,baseline=s.w11[i],tested=s.w11[j],kind=typ,value=v,
                        criterion=mark(typ,v) if i==3 else ('reversal' if typ in ('observed','lower') and v>=300 else 'no_confirmed_reversal')))
    b=pd.DataFrame(cases);print(b[b['mode']=='raw'].to_string(index=False))
    b.to_csv('check/delays.csv',index=False)
    print('max dE,dL,res',a.dE.max(),a.dL.max(),a.residual.max(),'guards',sum(a.fail!=0))
