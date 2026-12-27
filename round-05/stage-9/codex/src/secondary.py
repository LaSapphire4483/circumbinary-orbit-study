"""Summarize timing contrasts after primary scoring. Additional checks leave registered scores intact."""
from score import *
def checks():
    e=pd.read_csv('part2/events.csv')
    w=pd.read_csv('part2/width.csv')
    q=pd.read_csv('part2/pairs.csv')
    st=pd.read_csv('part2/interaction.csv')
    result=[]
    for (s,n),t in e.groupby(['start','n']):
        u=t.set_index('arm')
        for ramp,abrupt in [('Nr','N'),('Tr','T'),('Dr','D')]:
            a=u.loc[ramp];b=u.loc[abrupt]
            cut=min(a.cut,b.cut)
            kind,delay=contrast(b.raw,a.raw,cut)
            result.append(dict(start=s,n=n,ramp=ramp,abrupt=abrupt,ramp_minus_abrupt=delay,kind=kind))
    r=pd.DataFrame(result);r.to_csv('part2/ramp.csv',index=False)
    print('ramp minus abrupt delays (yr, verify bounds)')
    print(r[r.abrupt=='N'].round(3).to_string(index=False))
    print('Check phase re-anchoring, all segment windings')
    # The instantaneous shrink rescaling preserves binary orientation and the stellar barycentre.
    # The shift in unwrapped angle over a segment must reduce to the endpoint difference.
    cross=[]
    for row in e.itertuples():
        s,n,j=row.start,row.n,labels.index(row.arm)
        with np.load(f'part2/s{s}_{n}.npz') as z:
            l=row.stop-s;states=z['states'][:l+1,[0,1,2,j+3]];m=z['stats'][:l,j]
            bad=int(z['bad'][j]);when=int(z['when'][j])
            assert (bad==0 and when==0 and row.stop==1500)or(bad>0 and row.stop<1500 and when>0)
            assert np.isfinite(m).all()
            assert np.array_equal(archive(9)[s],states[0])
            z0,lp,a=orb(states[:,3]-states[:,:2].mean(1))
            lb=np.arctan2(*(states[:,1,:2]-states[:,0,:2]).T[::-1])
            psi=11*lp-2*lb-9*np.angle(z0)
            mismatch=abs(np.angle(np.exp(1j*(np.diff(psi)-m[:,0])))).max()
            assert mismatch<1e-8
            cross.append(dict(start=s,n=n,arm=row.arm,segments=l,max_rad=mismatch))
        for pair in ['10-11','11-12']:
            d=w[(w.start==s)&(w.n==n)&(w.arm==row.arm)&(w.pair==pair)]
            assert d[d.window=='all'].segments.sum()==d[d.window!='all'].segments.sum()
            assert d[d.window=='all'].active_samples.sum()==d[d.window!='all'].active_samples.sum()
            if pair=='10-11' and row.arm in ['N','D']:assert d.active_samples.sum()==0
            if pair=='10-11' and row.arm in ['Nr','Dr']:assert d[d.window=='all'].active_samples.sum()==15999
    a=pd.DataFrame(cross);a.to_csv('part2/winding_check.csv',index=False)
    print('endpoints checked',a.segments.sum(),'max rad',a.max_rad.max())
    # Group the sign claims for all resolutions and measurement definitions
    out=[]
    for (s,g),v in q.groupby(['start','arm']):
        d=dict(start=s,arm=g)
        for name,group in v.groupby('mode'):
            d[name]=group.sign.iloc[0] if group.sign.nunique()==1 else 'mixed'
        signed=v[v['mode'].isin(['raw','velocity'])]
        d['direction']=signed.sign.iloc[0] if signed.sign.nunique()==1 else 'mixed'
        d['large']=d['direction'] in ('earlier','later') and (abs(signed.years)>=300).all()
        out.append(d)
    g=pd.DataFrame(out)
    g.to_csv('part2/directions.csv',index=False)
    print(g[g.arm.isin(['N','Nr','S'])].to_string(index=False))
    print('first loss by historical crossing')
    print(e.pivot(index=['start','n'],columns='arm',values='by1385').to_string())
    print('offset extrema and gaps',e[['switch_dv','max_dv','emax']].max().to_dict())
if __name__=='__main__':checks()
