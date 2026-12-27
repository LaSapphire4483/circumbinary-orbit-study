from integrate import *
from projection import harmonics

def first(b):
    ix=np.flatnonzero(b)
    return int(ix[0]) if len(ix) else -1
def removed(t,name):
    m,w=settings[name]
    if m is None:return 0.
    if w==0:return float(t>=m)
    return .5*(1-np.cos(np.pi*np.clip((t-m)/w+.5,0.,1.)))
def width_check(p,f,j):
    z,a=measures(p[None])
    e,a=abs(z[0,0]),a[0,0]
    d=np.linalg.norm(p[1,:2]-p[0,:2])
    half=lambda k:a*math.sqrt((1.-f if k==10 else 1.)*(16./3)*abs(harmonics(e,d/(2*a),k,1024,False)[0][-1]))
    h=10+2*j
    return (half(h)+half(11))/(d*abs((h*.5)**(2/3)-5.5**(2/3)))
def load(fn,lib):
    with np.load(fn) as z:
        name=str(z['name']);start=int(z['start']);n=int(z['n'])
        arc=archive(9);q=z['states'];k=start+len(q)-1
        assert np.array_equal(q[0],arc[start])
        np.testing.assert_allclose(z['clock'],H*np.arange(start,k+1),atol=1e-8,rtol=0)
        hist=np.concatenate([arc[:start],q])
        raw,d=outer(hist)
        vel=np.array([vcorr(lib,v,[removed(i,name)]) for i,v in enumerate(q)])
        kin,dk=outer(np.concatenate([arc[:start],vel]))
        md=pd.Series(d).rolling(3,center=True,min_periods=1).median()
        signal=(np.arange(len(d))*H>=6000)&(abs(d)>180)
        pers=first(signal[:-2]&signal[1:-1]&signal[2:])
        med=first((np.arange(len(d))*H>=6000)&(abs(md)>180))
        returns=np.where(signal[:-1]&~signal[1:])[0]+1
        g=pd.DataFrame(z['stats'],columns=z['cols'])
        assert len(g)==k-start and (g.end.to_numpy()==np.arange(start+1,k+1)).all()
        row=dict(arm=name,n=n,start=start,stop=k,status=str(z['status']),bad=int(z['bad']),raw=raw,persist=pers,med=med,velocity=kin,
               direction=int(np.sign(d[raw])) if raw>=0 else 0,returns=len(returns),return_edges=' '.join(map(str,returns)),
               final=d[-1],peak_e=g.emax.max(),dE=g.dE.max(),dL=g.dL.max(),max_step_rad=g[['jump10','jump11']].max().max(),
               final_outside=bool(signal[-1]))
        assert max(row['dE'],row['dL'])<1e-8 and row['max_step_rad']<np.pi
        g.insert(0,'n',n);g.insert(0,'arm',name)
        g['angle']=d[start+1:];g['vel_angle']=dk[start+1:]
        for j in [10,11]:g[f'net{j}']=g[f'psi{j}'].cumsum()/(2*np.pi)
        widths=[]
        if start==1360:
            assert raw>start
            for window,end in [('before',raw-1),('inclusive',raw)]:
                length=end-start
                sub=g.iloc[:length]
                for j,h in enumerate([10,12]):
                    key=f'S{h}'
                    i=int(sub[key].idxmax())
                    sample=int(sub.loc[i,f'i{h}'])
                    at=i+sample/n
                    peak=sub[key].max()
                    independent=width_check(z['peak'][2*i+j],removed(at,name),j)
                    err=abs(peak-independent)
                    assert err<1e-5
                    off=z['offsets'][:length,:,j].max(axis=0)
                    count=sub[f'count{h}'].sum()
                    num=sub[f'high{h}'].sum()
                    widths.append(dict(arm=name,n=n,window=window,through=end,pair='10-11' if j==0 else '11-12',
                     active_years=H*count/n,active_samples=int(count),peak=peak,peak_edge=start+at,
                     direct=independent,err=err,over_samples=int(num),over_total_days=num*H/n*365.25,
                     joint=int(sub[f'jointly{h}'].sum()),offsets=len(off),coarse_hits=int(sum(off>1)),
                     coarse_min=off.min(),coarse_max=off.max(),net10=sub.net10.iloc[-1],net11=sub.net11.iloc[-1]))
    return row,g,widths
def main(root):
    lib=libopen()
    jobs=sorted(Path(root).glob('*.npz'))
    rows=[];gs=[];ws=[]
    for file in jobs:
        r,g,w=load(file,lib)
        rows.append(r);gs.append(g);ws+=w
    x=pd.DataFrame(rows)
    assert len(x)==(4 if root=='part1' else 20)
    x.to_csv(root+'/events.csv',index=False)
    pd.concat(gs).to_csv(root+'/segments.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    print(x[['arm','n','stop','raw','persist','med','velocity','direction','returns','peak_e']].to_string(index=False))
    print(x[['dE','dL','max_step_rad']].max())
    if ws:
        y=pd.DataFrame(ws)
        y.to_csv(root+'/widths.csv',index=False)
        print(y[['arm','n','window','pair','peak','err','joint','over_total_days','coarse_hits']].to_string(index=False))
if __name__=='__main__':main(sys.argv[1])
