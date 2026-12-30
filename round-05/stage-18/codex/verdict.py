"""Frozen hypotheses. Universal and existential decisions are distinct."""
from stateaudit import *
def csvread(name):return pd.read_csv(name+'.csv',float_precision='round_trip',keep_default_na=False)
def compare():
    a=csvread('gains');pairs=[];verdicts=[]
    by=a.set_index(['model','center','n','power','t','direction'])
    for (model,j,n,pw,t),group in a.groupby(['model','center','n','power','t']):
        assert len(group)==8
        def record(lhs,rhs,k):
            x=by.loc[(model,j,n,pw,t,lhs)];y=by.loc[(model,k,n,pw,t,rhs)]
            val=x.G/y.G;ok=x.eligible and y.eligible and y.G>1.e-12
            key=f'{lhs}/{rhs}' if j==k else f'{lhs}_C128/N96'
            pairs.append(dict(model=model,center=j,other=k,seed=x.seed,source=x.source,n=n,power=pw,t=t,contrast=key,
                numerator=x.G,denominator=y.G,ratio=val,eligible=ok,classification='unresolved' if not ok else 'larger' if val>=2 else 'smaller' if val<=.5 else 'close' if .8<=val<=1.25 else 'intermediate'))
        for x,y in [('flat','direct'),('flip','direct'),('swap','direct'),('swaprev','swap'),('turn','direct'),('turn0','flat'),('normal','direct')]:record(x,y,j)
        if j<2:
            for direction in directions:record(direction,direction,j+2)
    p=tab('comparisons',pairs)
    b=csvread('reconstruction')
    z=csvread('direct');d=z[z.model=='Y'].copy()
    d['eligible']=[by.loc[('Y',u.center,u.n,u.power,u.t,'direct')].eligible for u in d.itertuples()]
    witnesses=[]
    def judge(name,g,pass_mask,t,criteria,exist=False):
        assert len(g) and len(g)==len(pass_mask)
        good=g.eligible.to_numpy(dtype=bool);passed=np.asarray(pass_mask,dtype=bool)
        yes=int((good&passed).sum());no=int((good&~passed).sum());miss=len(g)-yes-no
        status=('supported' if yes else 'unresolved' if miss else 'refuted') if exist else ('refuted' if no else 'unresolved' if miss else 'supported')
        v=g.ratio[good]
        verdicts.append(dict(test=name,t=t,criteria=criteria,quantifier='any'if exist else 'all',cells=len(g),agree=yes,counter=no,unresolved=miss,verdict=status,low=v.min(),high=v.max()))
        for i,row in enumerate(g.itertuples()):
            witnesses.append(dict(test=name,model=row.model,center=row.center,n=row.n,power=row.power,t=t,value=row.ratio,status='unresolved' if not good[i] else 'meets' if passed[i] else 'does_not_meet'))
    for t in [1740,0]:
        # t=0 denotes the dense-window RMS, never a physical time.
        def view(label,m='Y'):return p[(p.t==t)&(p.contrast==label)&(p.model==m)].copy()
        def window(g):return g.ratio.between(.8,1.25)
        f=d[d.t==t].copy();f['ratio']=f.res
        judge('A0',f,f.ratio<=.2,t,'direct E <= .20')
        g=view('flat/direct');g=g[g.seed=='C128'];judge('B1a',g,g.ratio<=.5,t,'C128 flat/direct <= .5')
        g=view('flip/direct');judge('B1b',g,window(g),t,'flip/direct close')
        for index,label in enumerate(['direct','swap','swaprev']):
            g=view(label+'_C128/N96');judge('B2'+('abc'[index]),g,g.ratio>=2 if not index else g.ratio<=.5,t,label+' C128/N96 '+('>= 2' if not index else '<= .5'))
        g=view('turn/direct');judge('B3a',g,window(g),t,'turn/direct close')
        g=view('turn0/flat');judge('B3b',g,~g.ratio.between(.5,2),t,'turn0/flat outside [.5, 2]',True)
        g=b[(b.model=='Y')&(b.t==t)].copy();g['eligible']=g.all_eligible;g['ratio']=g.error
        judge('B4',g,g.ratio<=.20,t,'linear vector residual <= .20')
        for label in ['direct','flip','swap','swaprev','turn']:
            f=g[g.direction==label];judge('B4_'+label,f,f.ratio<=.20,t,'linear vector residual <= .20')
        g=view('turn/direct','Kepler');judge('K1',g,window(g),t,'turn/direct close')
        g=view('flat/direct','Kepler');judge('K2',g,g.ratio<=.5,t,'flat/direct <= .5')
    tab('witnesses',witnesses)
    out=tab('verdict',verdicts);print(out[out.t==1740].to_string(index=False))
    for name,df in [('endpoint',a[a.t==1740]),('window',a[a.t==0])]:
        m=df.groupby(['model','seed','direction']).agg(low=('G','min'),high=('G','max'),pass_count=('eligible','sum'),count=('G','size'),peak_mid=('mid','max')).reset_index()
        m.to_csv(name+'.csv',index=False)
    assert len(a)==4224 and len(b)==2640
if __name__=='__main__':compare()
