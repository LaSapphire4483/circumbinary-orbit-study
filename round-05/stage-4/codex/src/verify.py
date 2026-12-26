import numpy as np,pandas as pd,json
from pathlib import Path
r=Path('results')
c=json.loads(Path('inputs/v1_calibration.json').read_text());T=c['t_end']; H=T/1500
mu=4*np.pi**2; A=c['a_p_res']; V=(mu/A)**.5
def norm(x):return np.sqrt((x*x).sum(axis=-1))
def kepler(x,t):
    # Complex-step compatible, f and g from eccentric anomaly increment
    R=x[:2];U=x[2:];r0=norm(R);a=1/(2/r0-U@U/mu)
    nu=np.sqrt(mu/a**3);b=R@U/np.sqrt(mu*a); E=nu*t
    for i in range(10):
        E=E-(E-(1-r0/a)*np.sin(E)+b*(1-np.cos(E))-nu*t)/(1-(1-r0/a)*np.cos(E)+b*np.sin(E))
    f=1-a/r0*(1-np.cos(E));g=(r0/a*np.sin(E)+b*(1-np.cos(E)))/nu
    y=f[:,None]*R+g[:,None]*U
    fd=-np.sqrt(mu*a)*np.sin(E)/r0/norm(y);gd=1-a/norm(y)*(1-np.cos(E))
    return np.column_stack((y,fd[:,None]*R+gd[:,None]*U))
k=np.load(r/'kepler.npz');t=k['t']
x=k['states'][0,3];eta=1e-20
z=kepler(x+np.array([1j*eta*A,0,0,0]),t)
exact=np.log(norm(z.imag/eta/[A,A,V,V]))
print('Kepler analytic rate',exact[-1]/T,'max position error (AU)',norm(z.real[:,:2]-k['states'][:,3,:2]).max())
p=np.load(r/'static.npz')['states'][:,:3];m=np.array([.5,.5,.03])
energy=(norm(p[:,:,2:])**2@m)/2
for i,j in [(0,1),(0,2),(1,2)]:energy-=mu*m[i]*m[j]/norm(p[:,i,:2]-p[:,j,:2])
L=(p[:,:,0]*p[:,:,3]-p[:,:,1]*p[:,:,2])@m
print('static massive subsystem relative ranges E, L',np.ptp(energy)/abs(energy[0]),np.ptp(L)/abs(L[0]))
res=[]
for name in ['kepler','static','coarse','fine']:
    v=np.load(r/f'tangent_{name}.npz')
    assert v['deviation'].max()<1e-12
    rates=[]
    for j,lag in enumerate([1,4]):
        cumulative=np.r_[0.,v['logs'][lag-1::lag,j].cumsum()]
        if name=='kepler': print('Kepler max absolute cumulative log-growth discrepancy',lag,np.max(abs(cumulative-exact[::lag])))
        rates.append(cumulative[4//lag::4//lag])
        ti=t[::lag]
        for l,h in [(0,12000),(12000,19000),(19000,T),(0,T)]:
            mask=np.flatnonzero((ti>=l-1e-6)&(ti<=h+1e-6))
            i,k=mask[0],mask[-1]
            res.append(dict(case=name,lag=lag,start=l,end=h,actual_start=ti[i],actual_end=ti[k],rate=(cumulative[k]-cumulative[i])/(ti[k]-ti[i])))
    print(name,'max absolute log difference at common times',np.max(abs(rates[0]-rates[1])))
a=pd.DataFrame(res);a.to_csv(r/'tangent.csv',index=False)
print(a.pivot(index=['case','lag'],columns=['start','end'],values='rate').to_string())
g=pd.read_csv(r/'grouped.csv');e=pd.read_csv(r/'events.csv')
for row in e.query("window=='full' and n==1600 and case in ['coarse','fine']").itertuples():
    a=g[(g['case']==row.case)&(g['window']==row.window)&(g.n==row.n)&(g.sign==row.sign)]
    print(row.case,row.sign,row.D_year,row.G_year,row.G_year-row.D_year)
    for yr in [row.D_year,row.G_year]:
        q=a.iloc[abs(a.year-yr).argmin()]
        print('G, vec, max-fit',q.G,q.delta_vector,max(q.fit_rms_ref,q.fit_rms_shadow))
