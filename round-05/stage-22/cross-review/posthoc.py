"""Unregistered, post-seal check of gain ordering. No changes to either sealed file set."""
from paired import *
import run,concurrent.futures as cf
schedule={'j1_m1':[1.0375,1.04625,1.055],'j1_p1':[1.0225,1.02375,1.025]}
def process(case):
    tag,n,arm=case
    z=run.initial22(tag);a,b=ab(tag);basis=point(tag);slist=schedule[tag]+[schedule[tag][1]]
    cols=[]
    for i,s in enumerate(slist):
        x=s*a/np.sqrt(1-a*a);v=(basis[2+int(i==3)]+x*basis[1])/np.sqrt(1+x*x)
        assert abs(norm(v)-1)<1e-14
        z[i+5]=v*units;cols.append(v)
    y,m,d=ctls.records(jobs[tag,arm,n]);arr=[]
    for k in range(20):
        rc,batch,aud=run.one(lib,z,dict(n=n,remove=arm),k)
        assert not rc;arr.append(batch)
    arr=np.vstack(arr)
    assert same(y[1:],arr[:,0]) and same(m[1:],(arr[:,1:5]/units).transpose(0,2,1))
    out=[]
    for i,s in enumerate(slist):
        D=arr[-1280:,5+i]/units;mv=m[-1280:]@cols[i]
        out.append(dict(id=tag,n=n,remove=arm,tangent='t' if i!=3 else 'u',s=s,slot=['left','inside','right','inside'][i],steps=n*20,D=ctls.rms(D),Mv=ctls.rms(mv),col=ctls.rel(mv,D),direct_sha256=sha((arr[:,5+i]/units).tobytes()),vector_hex=' '.join(i.hex()for i in cols[i]),array=D.copy()))
    return out
if __name__=='__main__':
    os.chdir(CD);jobs=ctls.jobs22();lib=run.getlib()
    for k in range(20):run.block(k)
    cases=[(a,b,c)for a in schedule for b in [96000,128000]for c in [0,1]]
    results={}
    with cf.ThreadPoolExecutor(max_workers=3) as p:
        for k,f in zip(cases,p.map(process,cases)):
            results[k]=f;print(k,flush=True)
    os.chdir(OD)
    rows=[]
    for tag,n,arm in cases:
        for i,r in enumerate(results[tag,n,arm]):
            r['grid']=ctls.rel(results[tag,96000,arm][i]['array'],results[tag,128000,arm][i]['array'])
            assert r['grid']<=.1 and r['col']<=.01
            rows.append({k:v for k,v in r.items()if k!='array'})
    tab=save('posthoc_direct',rows)
    out=[]
    for (tag,tan,s,slot),g in tab.groupby(['id','tangent','s','slot']):
        vals={}
        for field in ['D','Mv']:
            p=g.pivot(index='n',columns='remove',values=field)
            v=(p[1]-p[0])/(p[1]+p[0])
            vals[field+'96']=v[96000];vals[field+'128']=v[128000];vals[field+'sign']=ctls.sig(v[96000],v[128000])
        assert vals['Dsign']==vals['Mvsign']!=0
        out.append(dict(id=tag,window='late',tangent=tan,s=s,slot=slot,**vals,maxcol=g.col.max(),maxgrid=g.grid.max()))
    print(save('posthoc_signs',out).to_string(index=False))
