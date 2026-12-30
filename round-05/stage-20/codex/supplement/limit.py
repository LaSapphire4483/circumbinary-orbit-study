from solver import *
t=read('geometry.csv');g=t[t.window.isin(['1740','late'])].copy()
g['floor']=np.abs(np.tanh(.5*g.q))
g['angular2']=(1-g.floor**2)*np.sin(np.radians(.5*g.dev_deg))**2
g['identity_abs']=np.abs(g.floor**2+g.angular2-g.rho**2)
g['length_fraction']=g.floor**2/g.rho**2
g['permitted_abs_q']=2*np.arctanh(np.sqrt(np.maximum(0,(.02**2-np.sin(np.radians(.5*g.dev_deg))**2)/np.cos(np.radians(.5*g.dev_deg))**2)))
g['hard_exclusion']=g.floor>.02
assert g.identity_abs.max()<1.e-12 and np.all((g.q.abs()<=g.permitted_abs_q)==g.near)
g.to_csv('supplement/limit.csv',index=False)
print('hard bound',2*np.arctanh(.02),'min length fraction',g.length_fraction.min(),'max dev',g.dev_deg.max())
print(g.groupby(['seed','model']).agg({'floor':['min','max'],'length_fraction':'min','dev_deg':'max'}))
rows=[]
for j,n in product((2,3),grids):
    with np.load(f'raw/pair_{j}_{n}.npz')as z:
        for k in [0,2,1]:
            x=(z['half'] if k==2 else oldsamples(j,n,k)).reshape(-1,6,4)[2303:2816]
            D=x[:,5]/units;M=(x[:,1:5]/units).transpose(0,2,1)
            g=norm(D);ix=g.argmin()
            a,b=weights(j);d=norm(M@a)-norm(M@b)
            swaps=np.flatnonzero(d[1:]*d[:-1]<=0)
            rows.append(dict(**meta(j),n=n,model=modes[k],i=ix,t=1729+ix/256,G=g[ix],endpoint=ix in [0,512],
                first=d[0],last=d[-1],min_d=min(d),max_d=max(d),brackets=len(swaps),maxrel=max(norm(M@v0[j]-D)/g)))
p=save('supplement/coarse',rows)
print(p[p.n==128000].to_string(index=False))
