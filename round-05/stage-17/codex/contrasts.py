"""B1 contrasts for the Codex continuation alone. a,b,c,d = C96k,C128k,N96k,N128k, within the same history."""
from orbit import *
from itertools import product
xy=['x','y','px','py']
def norm(s):return np.linalg.norm(s,axis=-1)
def rms(x):return np.sqrt(np.mean(x**2))
def first(t,x,k):
    ii=np.flatnonzero(abs(x)>k)
    return int(t[ii[0]])if len(ii) else -1
def peak(t,x):
    j=np.argmax(abs(x))
    return abs(x[j]),t[j]
def one(f):
    cols=xy+['canonical','velocity','a','e','ex','ey','longitude_deg']
    y=f[cols].to_numpy().copy();return y
def go():
    df=pd.read_csv('edges.csv',float_precision='round_trip')
    keep=[];terms=[];combo=[];curves=[]
    for seed,i in product(['C128','N96'],[1720,1800]):
        cases=[df[(df.seed==seed)&(df.epoch==i)&(df.source==src)&(df.n==n)].sort_values('t') for src,n in product('CN',G)]
        end=min(f.t.max() for f in cases);t=np.arange(i,end+1)
        for f in cases:assert np.array_equal(f.t.to_numpy()[:len(t)],t)
        v=np.array([one(f.iloc[:len(t)]) for f in cases])
        # Longitude contrasts are shortest signed arcs, never used to infer a crossing.
        a,b,c,d=v
        diffs={'source96':a-c,'source128':b-d,'gridC':b-a,'gridN':d-c,'total':d-a,'interaction':(d-c)-(b-a)}
        assert np.allclose(diffs['interaction'],(a-c)-(b-d),atol=2e-13,rtol=0)
        assert np.allclose(diffs['total'],diffs['gridC']-diffs['source128'],atol=2e-13,rtol=0)
        assert np.allclose(diffs['total'],diffs['gridN']-diffs['source96'],atol=2e-13,rtol=0)
        for tag,x in diffs.items():
            key=dict(seed=seed,epoch=i,contrast=tag)
            u=x[:,:4]/units; theta=x[:,4];vel=x[:,5];da=x[:,6];de=x[:,7]
            dl=(x[:,10]+180)%360-180;ev=norm(x[:,8:10]);dr=norm(u[:,:2]);dp=norm(u[:,2:]);D=norm(u)
            for k,j in enumerate(t):
                curves.append(dict(**key,t=j,can=theta[k],vel=vel[k],d=D[k],dr=dr[k],dp=dp[k],da=da[k],de=de[k],decvec=ev[k],dl_short=dl[k],**dict(zip(['dx','dy','dpx','dpy'],x[k,:4]))))
            for window,l,r in [('early',i,i+20),('full',i,end),('common',1800,end)]:
                k=(t>=l)&(t<=r)
                if not k.any():continue
                w=t[k];rec=dict(**key,window=window,start=w[0],cut=w[-1])
                for col,z in [('can',theta),('vel',vel),('d',D),('dr',dr),('dp',dp),('da',da),('de',de),('decvec',ev),('dl_short',dl)]:
                    y=z[k];mx,at=peak(w,y)
                    rec.update({col+'_peak':mx,col+'_at':at,col+'_rms':rms(y),col+'_end':y[-1],col+'_start':y[0]})
                rec['d_gain']=rec['d_end']/rec['d_start'] if rec['d_start']>0 else np.nan
                rec.update({'over'+str(k0):first(w,theta[k],k0) for k0 in (1,5,10,30,90)})
                keep.append(rec)
        for h,j in enumerate(t):
            def take(tag):return diffs[tag][h,4]
            key=dict(seed=seed,epoch=i,t=j)
            u1,u2=take('gridC'),-take('source128');v1,v2=-take('source96'),take('gridN')
            terms.append(dict(**key,a=a[h,4],b=b[h,4],c=c[h,4],d=d[h,4],grid_first=u1,src_second=u2,src_first=v1,grid_second=v2,
                         total=take('total'),interaction=take('interaction'),cancel1=abs(u1)+abs(u2)-abs(u1+u2),cancel2=abs(v1)+abs(v2)-abs(v1+v2)))
    tab('contrasts',keep);tab('effects',terms);tab('differences',curves)
if __name__=='__main__':go()
