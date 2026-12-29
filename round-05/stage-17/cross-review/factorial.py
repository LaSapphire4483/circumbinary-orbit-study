from readout import *
def slices(epoch):
    return [('first20',epoch,epoch+20),('full',epoch,1900),('common',1800,1900)]
def go():
    tab=read('edges.csv');pairs=[];contrasts=[];traces=[];terms=[];corners=[];body=[]
    for s,i in product(seeds,epochs):
        k0=dict(seed=s,epoch=i);win=slices(i);Y={};X={};t=np.arange(i,1901)
        for src,team,n in product('CN','CN',grids):
            label=f'{s}_{i}_{src}_base_{n}'
            a=tab[(tab.team==team)&(tab.id==label)].sort_values('t');assert np.array_equal(t,a.t)
            with load(L/(team+label+'.npz'))as z:
                u=np.column_stack([z['can'],z['vel'],z['p']])
            Y[src,team,n]=u
            X[src,team,n]=np.column_stack([u[::256],a[['a','e','ex','ey','ml']].values])
        for team,n in product('CN',grids):
            a=X['C',team,n];b=X['N',team,n]
            z=(Y['C',team,n][:20*256+1,2:]-Y['N',team,n][:20*256+1,2:])/scale
            vals=norm(z)
            body.append(dict(**k0,solver=team,n=n,initial=vals[0],last=vals[-1],gain=vals[-1]/vals[0],rms256=rms(vals[1:]),rms64=rms(vals[4::4]),rms20=rms(vals[256::256]),delta_a=abs(a[0,6]-b[0,6]),d1884=a[1884-i,0]-b[1884-i,0]))
        for kind,other,n in product(['source','solver','grid'],'CN',grids):
            if kind=='source':k1,k2=('C',other,n),('N',other,n);fd=other;g=n
            if kind=='solver':k1,k2=(other,'C',n),(other,'N',n);fd=other;g=n
            if kind=='grid':
                prod='C' if n==96000 else 'N';k1,k2=(prod,other,128000),(prod,other,96000);fd=other;g=prod
            key=dict(**k0,effect=kind,fixed=fd,other=g)
            diff=X[k1]-X[k2];den=Y[k1]-Y[k2];d=norm(diff[:,2:6]/scale);dy=norm(den[:,2:]/scale)
            assert np.allclose(dy[::256],d,atol=1e-15)
            can=diff[:,0];vel=diff[:,1];vec=norm(diff[:,8:10]);ml=(diff[:,10]+180)%360-180
            traces.append(pd.DataFrame(dict(**key,t=t,angle=can,physical=vel,d=d,dr=norm(diff[:,2:4]),dp=norm(diff[:,4:6]),da=diff[:,6],de=diff[:,7],dec=vec,dl=ml)))
            for name,l,r in win:
                e=(t>=l)&(t<=r);tt=t[e];sl=slice((l-i)*256+1,(r-i)*256+1);ca=can[e]
                rec=dict(**key,window=name,start=l,end=r,can=np.max(abs(ca)),at=tt[abs(ca).argmax()],signed_peak=ca[abs(ca).argmax()],theta_end=ca[-1],can_rms=rms(ca),velocity=max(abs(vel[e])),can256=max(abs(den[sl,0])),vel256=max(abs(den[sl,1])),d_peak=max(d[e]),d_rms=rms(d[e]),d0=d[e][0],d1=d[e][-1],d256_rms=rms(dy[sl]),d256_peak=max(dy[sl]),da=max(abs(diff[e,6])),de=max(abs(diff[e,7])),devec=max(vec[e]),ml=max(abs(ml[e])))
                rec.update({'over'+str(x):first(tt,abs(ca)>x) for x in [1,5,10,30,90]});contrasts.append(rec)
        for typ,fix in [('source_solver',96000),('source_solver',128000),('source_grid','C'),('source_grid','N'),('solver_grid','C'),('solver_grid','N')]:
            keys={'source_solver':[(o,p,fix) for o,p in product('CN','CN')],'source_grid':[(o,fix,q0)for o,q0 in product('CN',grids)],'solver_grid':[(fix,p,q0)for p,q0 in product('CN',grids)]}[typ]
            a,b,c,d=[X[k][:,:6]for k in keys]
            key=dict(**k0,kind=typ,fix=fix);inter=a-b-c+d
            assert np.allclose((a-c)+(c-d),a-d,atol=1.e-12)
            assert np.allclose((a-b)+(b-d),a-d,atol=1.e-12)
            u=dict(a=a,b=b,c=c,d=d,ac=a-c,bd=b-d,ab=a-b,cd=c-d,ad=a-d,I=inter)
            save=dict(**key,t=t)
            for field,A0 in u.items():save[field]=A0[:,0]
            save.update(I_state=norm(inter[:,2:]/scale),I_vel=inter[:,1],cancel1=abs(save['ac'])+abs(save['cd'])-abs(save['ad']),cancel2=abs(save['ab'])+abs(save['bd'])-abs(save['ad']))
            terms.append(pd.DataFrame(save))
            for name,l,r in win:
                keep=(t>=l)&(t<=r);tt=t[keep];z=dict(**key,window=name,start=l,end=r)
                for label in ['ac','bd','ab','cd','ad','I','I_state','I_vel','cancel1','cancel2']:
                    sub=save[label][keep];j=np.argmax(abs(sub))
                    z.update({label+'_max':abs(sub[j]),label+'_at':tt[j],label+'_signed':sub[j],label+'_rms':rms(sub)})
                pairs.append(z)
    pd.concat(terms).to_csv('squares.csv',index=False);pd.concat(traces).to_csv('contrasts_by_edge.csv',index=False)
    m=write('interactions',pairs);z=write('contrasts',contrasts);b=write('handoff',body)
    y=b[b.seed=='C128'].merge(b[b.seed=='N96'],on=['epoch','solver','n'],suffixes=['_c','_n'])
    for label in ['initial','last','gain','rms256','rms64','rms20','delta_a']:y[label]=y[label+'_c']/y[label+'_n']
    y.to_csv('source_ratios.csv',index=False)
    print(y[['epoch','solver','n','initial','last','gain','rms256','delta_a']].to_string(index=False))
    print(z[z.window=='full'][['seed','epoch','effect','fixed','other','can','at','over10','can256']].round(7).to_string(index=False))
    print(m.query('kind=="source_solver" and window=="full"')[['seed','epoch','fix','I_max','I_at','cancel1_max','cancel2_max']].to_string(index=False))
if __name__=='__main__':go()
