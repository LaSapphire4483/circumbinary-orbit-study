from analysis19 import *
def widened(ix,n):
    with np.load(f'supplement/wide_{ix}_{n}.npz')as z:
        assert z['precision']>=64 and z['row']==ix and z['n']==n and same(z['start'],starts[ix])
        assert z['stats'].shape==(11,5)and (z['stats'][:,2]==n).all()and (z['stats'][:,[1,3]]==0).all()
        assert z['stats'][:,4].max()<.44**2
        arr=z['hi'].astype(np.longdouble)+z['lo'];assert np.isfinite(arr).all()
        return np.vstack([starts[ix],arr.reshape(-1,4)])
def compare():
    subprocess.run(['sha256sum','--quiet','-c','supplement/raw.sha256'],check=True)
    d=[];vals=[];seps=[]
    for j in (2,3):
        for n in grids:
            with np.load('raw/'+tags[j,n,'Y']+'.npz')as z:
                x=np.concatenate([z['initial'][None],z['samples'].reshape(-1,6,4)])[:2817]
                M=(x[:,1:5,:]/units).transpose(0,2,1);D=x[:,5]/units
            b=widened(33*j,n)
            for r in pairs.query('center==@j and direction=="direct"').itertuples():
                ii,jj=r.plus//32,r.minus//32
                plus=widened(ii,n);minus=widened(jj,n)
                delta=(plus-minus)/units;h=norm(delta[0]);aligned=M@np.asarray(delta[0]/h,float)
                wide=np.asarray(delta/h,float)
                mid=norm(((plus-b)+(minus-b))/units)/norm(delta)
                archived=old(j,n,'direct')
                prev=(archived[ii][:2817]-archived[jj][:2817])/units/float(h)
                sel=slice(2304,2817);ts=1729+np.arange(513)/256
                k=dict(**ident(j,n,'Y'),power=r.power)
                for name,z0 in [('target',D),('rounded',aligned),('binary64',prev),('extended',wide)]:
                    vals.append(trough(z0[sel],dict(**k,kind=name),256))
                for pt in [2304,2560,2816]:
                    d.append(dict(**k,t=1720+pt//256,G_planned=norm(D[pt]),G_realized=norm(aligned[pt]),G_old=norm(prev[pt]),G_wide=norm(wide[pt]),
                                  delta_round=norm(D[pt]-aligned[pt]),old_error=norm(prev[pt]-aligned[pt]),wide_error=norm(wide[pt]-aligned[pt]),
                                  improved=norm(wide[pt]-aligned[pt])<norm(prev[pt]-aligned[pt]),mid=float(mid[pt]),signal=float(norm(delta[pt])),
                                  base_change=norm(np.asarray((b[pt]-x[pt,0])/units,float)),delta_old_wide=norm(prev[pt]-wide[pt])))
                seps.append(pd.DataFrame(dict(**k,t=ts,G_D=norm(D[sel]),G_Mreal=norm(aligned[sel]),G_old=norm(prev[sel]),G_wide=norm(wide[sel]),
                                 vector_error=norm(wide[sel]-aligned[sel]),mid=np.asarray(mid[sel],float))))
    data=pd.DataFrame(d)
    for _,z in data.groupby(['center','t']):
        assert len(z)==4
        factor=z.G_wide.max()/z.G_wide.min()
        data.loc[z.index,'wide_spread']=factor
        data.loc[z.index,'wide_gate']=bool(z.mid.max()<=.10 and z.signal.min()>1.e-12 and factor<=1.10)
    save('supplement/comparison',data);save('supplement/troughs',vals);save('supplement/curves',pd.concat(seps))
if __name__=='__main__':compare()
