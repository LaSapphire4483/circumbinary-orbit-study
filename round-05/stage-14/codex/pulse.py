"""Post-score diagnostic on existing output only. No new integration or hypothesis test."""
from audit import *
def main():
    build('flow');lib=loadlib('flow')
    ar=anchor()[...,0];j=65*np.arange(200)[:,None]+np.arange(2,66)[None,:]
    obs=pd.read_csv('events.csv');edge=pd.read_csv('edges.csv')
    rows=[];traces=[]
    for r in obs.to_dict('records'):
        a,n=r['arm'],r['n']
        z=np.load(f'data/{a}_{n}.npz')
        m=len(z['dense'])
        g=ar[j[:m]].reshape(-1,3,4)
        q=np.concatenate([g,z['dense'][...,0].reshape(-1,1,4)],axis=1)
        q=np.concatenate([past[1300:1301],q])
        frac=np.arange(len(q))/64
        w=.5*(1-np.cos(np.pi*np.clip((frac-.45)/.1,0,1)))
        v=np.array([vcorr(lib,p,f*np.array(masks[a])) for p,f in zip(q,w)])
        base=edge[(edge.arm==a)&(edge.n==n)]
        log=dict(arm=a,n=n,coordinate=1300+frac)
        for col,p in [('angle',q),('physical',v)]:
            raw=external(p)
            for rate in [32,64]:
                y=np.degrees(np.unwrap(raw[::64//rate])-raw[0])+base[col].iloc[0]
                assert max(abs(y[::rate]-base[col].to_numpy()))<1e-6
                hit=np.abs(y)>180
                enters=np.flatnonzero(hit[1:]&~hit[:-1])+1
                returns=np.flatnonzero(~hit[1:]&hit[:-1])+1
                def coords(x):return ' '.join(f'{1300+i/rate:.6f}' for i in x)
                rows.append(dict(arm=a,n=n,density=rate,channel=col,first=1300+enters[0]/rate if len(enters) else -1,
                    sign=int(np.sign(y[enters[0]])) if len(enters) else 0,peak=max(abs(y)),entries=coords(enters),
                    back=coords(returns),count=len(returns),last_entry=1300+enters[-1]/rate if len(enters) else -1))
                if rate==64:log[col]=y
        traces.append(pd.DataFrame(log))
    s=pd.DataFrame(rows);u=pd.read_csv('sampling.csv',keep_default_na=False)
    for v in s.query('channel=="angle"').itertuples():
        r=u[(u.arm==v.arm)&(u.n==v.n)&(u.density==v.density)].iloc[0]
        assert r['first']==v.first and r['returns']==v.back and r['entries']==v.entries
    s.to_csv('pulse-check.csv',index=False)
    pd.concat(traces).to_csv('pulse-traces.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    print('separate velocity check on all archived samples passed')
if __name__=='__main__':main()
