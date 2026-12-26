"""Post hoc local numerical sensitivity. Recompute event neighborhoods and all
high endpoint discrepancies at twice the interpolation resolution."""
from replay import *
df=pd.read_csv('replay_segments.csv')
event=pd.read_csv('paired_events.csv').query("mask=='all' and window=='full' and G_limit==0.01")
def one(args):
    tag,k,ix=args
    z=np.load(root/f's4_p7_{tag}_{signs[k]}.npz')
    b=np.zeros((len(ix),10,4))
    for j,body in enumerate(['s1','s2','out']):
        b[:,j]=np.stack([z[body+'_'+f][ix] for f in ['x','y','vx','vy']],axis=1)
    planet=np.column_stack([z['p'+f+'_inert'] for f in ['x','y','vx','vy']])
    b[:,3:]=planet[ix,None,:]
    scale=z['kick_scales_half'][ix]; mean=b[:,:2].mean(axis=1)
    b[:,:2]=mean[:,None]+(b[:,:2]-mean[:,None])*scale[:,None,None]**np.array([1.,1.,-.5,-.5])
    dt=np.diff(z['t_yr'])[ix]/64000
    x=np.empty((ns,6,4))
    p=np.empty((len(ix),ns),complex);u=np.empty_like(p);e=[]
    for j,i in enumerate(ix):
        assert lib.block(b[j],dt[j],64000,ns,0,x)==0
        q=x[:,:,0]+1j*x[:,:,1]
        center=(q[:,0]+q[:,1])/2
        p[j]=q[:,3]-center;u[j]=q[:,2]-center
        e.append(np.linalg.norm(b[j,3,:2]-planet[i+1,:2]))
    return p,fit(p,u.conj()/abs(u),np.hanning(ns)/np.hanning(ns).sum()),np.array(e)
if __name__=='__main__':
    rows=[]
    with Pool(3) as pool:
        for tag in ['ias15','whfast_dt','whfast_dt2']:
            s=df[(df['case']==tag)&(df.window=='full')].copy()
            use=set(s[(s.ref_endpoint_err>.0003)|(s.shadow_endpoint_err>.0003)].segment)
            for row in event[event['case']==tag].itertuples():
                for t in [row.D_year,row.G_year]:
                    group=int(t/(5*cal['t_end']/1500))
                    use.update(range(5*(group-1),5*(group+3)))
            ii=np.array(sorted(use))
            p=pool.map(one,[(tag,j,ii) for j in range(3)])
            for j,sg in [(1,'+'),(2,'-')]:
                f=s[(s.sign==sg)&s.segment.isin(ii)].copy()
                assert np.array_equal(f.segment,ii)
                f['D_fine']=np.median(abs(p[j][0]-p[0][0])[:,1:-1],axis=1)
                f['G_fine']=np.sqrt(np.mean((p[j][1]-p[0][1])**2,axis=1))/A
                f['max_fine_err']=np.maximum(p[0][2],p[j][2])
                print(tag,sg,len(ii),'max high-res mismatch',f.max_fine_err.max(),'max D and G changes',abs(f.D-f.D_fine).max(),abs(f.G-f.G_fine).max(),flush=True)
                rows.append(f)
    a=pd.concat(rows); a.to_csv('refined_subset.csv',index=False)
    for (tag,sg),b in a.groupby(['case','sign']):
        c=df[(df['case']==tag)&(df.sign==sg)&(df.window=='full')].set_index('segment').copy()
        for col,thr in [('D',.1),('G',.01)]:
            c.loc[b.segment,col]=b[col+'_fine'].values
            x=c[col].values.reshape(-1,5)
            above=np.median(x,axis=1)>thr
            i=np.flatnonzero(above[:-2]&above[1:-1]&above[2:])[0]
            old=event[(event['case']==tag)&(event.sign==sg)][col+'_year'].iloc[0]
            print(tag,sg,col,'event shift',c.year.iloc[i*5+2]-old)
