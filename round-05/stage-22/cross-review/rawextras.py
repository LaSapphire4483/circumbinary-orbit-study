"""Additional checks on original traces. The curves here use only stored matrices."""
from paired import *
def extras(data,db):
    hashfields(data)
    q=read('native.csv');q['identical']=1;save('matched_replays',q[['stage','run','steps','identical']])
    rows=[];detail=[]
    for side in 'CN':
        for (tag,arm,n),(y,m,d) in db[side].items():
            start=point(tag);v=start[4:]
            D=np.einsum('kij,lj->kli',m,v)
            rel=norm(d-D)/norm(d);c=np.unravel_index(np.argmax(rel),rel.shape)
            d0,d1=[db[side][tag,arm,l][2]for l in (96000,128000)]
            errs=norm(d0-d1)/norm(d1);f=np.unravel_index(np.argmax(errs),errs.shape)
            sym=np.kron([[0.,1.],[-1.,0.]],np.eye(2));M=m[-1]*(units[:,None]/units[None,:])
            row=dict(team=side,id=tag,remove=arm,n=n,col=rel[c],coltime=1720+c[0]/256,mode='TWJF'[c[1]],grid=errs[f],gridtime=1720+f[0]/256,gridmode='TWJF'[f[1]],cond_end=np.linalg.cond(m[-1]),sym_end_physical=np.linalg.norm(M.T@sym@M-sym))
            rows.append(row)
            if tag not in ['j1_p1','j1_m1'] or n!=128000:continue
            lo,hi=(1.0222,1.0254) if tag=='j1_p1' else (1.0355,1.0585)
            a,b=ab(tag)
            T=m[-1280:].astype(np.longdouble)@start[2];B=(m[-1280:].astype(np.longdouble)@start[1])*(a/np.sqrt(1-a*a))
            for s in np.linspace(lo,hi,601):
                x=s*a/np.sqrt(1-a*a)
                gain=np.sqrt(np.sum((T+s*B)**2)/(1280*(1+x*x)))
                detail.append(dict(team=side,id=tag,s=s,arm=arm,G=float(gain)))
    z=save('B_dense',rows)
    print(z.groupby('team')[['col','grid','cond_end','sym_end_physical']].max())
    print(z.loc[z.groupby('team').col.idxmax(),['team','id','mode','remove','n','col','coltime']])
    p=pd.DataFrame(detail).pivot(index=['id','s'],columns=['team','arm'],values='G')
    out=pd.DataFrame({t:(p[t,1]-p[t,0])/(p[t,1]+p[t,0])for t in 'CN'}).reset_index()
    print('max gap on displayed curves',abs(out.C-out.N).max());save('posthoc_curves',out)
