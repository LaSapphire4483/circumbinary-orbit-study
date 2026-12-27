from audit import *
from projection import series
def state(ph,w,s):
    return np.load(src/'p2_states'/f'p2_p{ph:02d}_L20_w11_{w:04d}_{s}.npz')['states']
def bare():
    module=setup(4)
    rows=[]
    for rtag in ('tol12','tol13'):
        root=state(1,250,rtag)[1380-1230]
        for n in [32000,64000,128000,256000]:
            p=np.vstack([root[:3],np.tile(root[3:],(4,1))])
            out=np.empty((1600,7,4));err=np.zeros(4);bad=np.zeros(4,np.int32)
            spec=np.tile([0.,0.,0.,20.],(4,1))
            kick(p,H);c0=constants(p)
            rc=module.segment(p,H/n,n,4,spec,out,err,bad)
            c1=constants(p);kick(p,H)
            assert not rc and not np.any(bad)
            q=np.concatenate([root[None],out[:,:4]])
            x,y,u,v=(q[:,3]-q[:,:2].mean(axis=1)).T
            r=np.hypot(x,y);h=x*v-y*u
            e=np.hypot(v*h/gm-x/r,-u*h/gm-y/r)
            energy=.5*(u*u+v*v)-gm/r
            a=-gm/(2*energy)
            rows.append(dict(rtag=rtag,n=n,guard=bad[0],e0=e[0],max_e=e.max(),bound_e_max=e[energy<0].max(),
                final_e=e[-1],a_end=a[-1],r_end=r[-1],e_pos_count=sum(energy>=0),final_E=energy[-1],min_r=r.min(),
                crosses_half=bool(np.any(e>=.5)),dE=abs(c1[0]/c0[0]-1),dL=abs(c1[1]/c0[1]-1)))
    b=pd.DataFrame(rows);b.to_csv(dest/'scatter.csv',index=False)
    print(b[['rtag','n','max_e','bound_e_max','final_e','a_end','r_end','final_E']].round(5).to_string(index=False))
def widths():
    rows=[]
    for p in [1,6,9]:
        for w in (1,0):
            q=state(p,1000*w,'tol13')
            z,a=measures(q);a=a[:,0];e=np.abs(z[:,0])
            d=np.linalg.norm(q[:,1,:2]-q[:,0,:2],axis=1)
            assert e.max()<.5
            amp={k:np.abs(series(e,d/(2*a),k)) for k in (10,11,12)}
            h={k:np.sqrt(16/3*amp[k])*a for k in amp}
            d0={k:d*(k/2)**(2/3) for k in amp}
            for other in (10,12):
                sep=abs(d0[11]-d0[other])
                for i in range(len(q)):
                    rows.append(dict(phase=p,w11=w,k=other,edge=1230+i,e=e[i],a=a[i],half_neighbor=h[other][i],half_11=h[11][i],
                         sep=sep[i],bare=(h[other][i]+h[11][i])/sep[i],weighted=(h[other][i]+np.sqrt(w)*h[11][i])/sep[i],
                         pre=1230+i<{1:1354,6:1325,9:1385}[p]))
    v=pd.DataFrame(rows);v.to_csv(dest/'widths.csv',index=False)
    summed=[]
    for sl,x in [('pre',v[v.pre]),('all',v)]:
        for (p,w,k),g in x.groupby(['phase','w11','k']):
            summed.append(dict(phase=p,w11=w,k=k,sample=sl,n=len(g),bare_max=g.bare.max(),weighted_max=g.weighted.max(),
                gt1=(g.weighted>=1).sum(),peak_edge=g.loc[g.weighted.idxmax(),'edge']))
    s=pd.DataFrame(summed);s.to_csv(dest/'width_summary.csv',index=False)
    print(s[s.k==10].round(4).to_string(index=False))
def tails():
    z=read(dest/'audit.csv')
    rows=[]
    for r in z[z.guard>0].itertuples():
        s=np.load(src/'p2_states'/(r.tag+'.npz'))
        x,y,u,v=(s['states'][r.valid_last-1230+1,3]-s['states'][r.valid_last-1230+1,:2].mean(0))
        R=np.hypot(x,y);h=x*v-y*u
        e=np.hypot(v*h/gm-x/R,-u*h/gm-y/R);a=1/(2/R-(u*u+v*v)/gm)
        t=s['states'][:r.valid_last-1230+1];e0=abs(measures(t)[0][:,0])
        bad=np.flatnonzero(e0>=.5)
        rows.append(dict(tag=r.tag,guard=r.guard,loss=r.seg_unlock,final_valid=r.valid_last,first_stored_e_ge_half=int(bad[0])+1230 if len(bad) else -1,max_valid_e=e0.max(),next_e=e,next_a=a,next_radius=R))
    v=pd.DataFrame(rows);v.to_csv(dest/'tails.csv',index=False)
    print(v[['tag','loss','final_valid','first_stored_e_ge_half','max_valid_e']].round(3).to_string(index=False))
if __name__=='__main__':bare();widths();tails()
