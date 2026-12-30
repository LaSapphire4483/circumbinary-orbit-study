"""Post-seal independent reference in eccentric-anomaly coordinates for all 132 Stage 18 initial rows."""
from inputs18 import *
import mpmath as mp
mp.mp.dps=60
mu0=4*mp.pi**2
t=mp.mpf(H)*20
center=[sum(mp.mpf(float(x)) for x in q[420,:2,k])/2 for k in range(4)]
def orbit(u):
    x,y,v,w=[mp.mpf(float(a))-b for a,b in zip(u,center)]
    h=x*w-y*v;r=mp.sqrt(x*x+y*y);a=1/(2/r-(v*v+w*w)/mu0)
    ex=w*h/mu0-x/r;ey=-v*h/mu0-y/r;e=mp.sqrt(ex*ex+ey*ey)
    assert h>0 and 0<e<1
    E=mp.atan2((x*v+y*w)/mp.sqrt(mu0*a),1-r/a);n=mp.sqrt(mu0/a**3)
    mean=E-e*mp.sin(E)+n*t
    E=mp.findroot(lambda z:z-e*mp.sin(z)-mean,mean)
    cc,ss=mp.cos(E),mp.sin(E);l=mp.sqrt(1-e**2)
    X=a*(cc-e);Y=a*l*ss;f=a*n/(1-e*cc);V=-f*ss;W=f*l*cc
    return [(ex*X-ey*Y)/e,(ey*X+ex*Y)/e,(ex*V-ey*W)/e,(ey*V+ex*W)/e]
def axis(u):
    x,y,v,w=[mp.mpf(float(a))-b for a,b in zip(u,center)]
    return 1/(2/mp.sqrt(x*x+y*y)-(w*w+v*v)/mu0)
def diff(u,v):return np.array([float(x-y)for x,y in zip(u,v)])/scale
def vector(row,prefix):
    return np.array([float.fromhex(getattr(row,prefix+'_'+k))for k in ['x','y','px','py']])
def unit(a):return a/norm(a)
end=[orbit(s)for s in starts];A=[axis(s)for s in starts]
key=['center','direction','power']
c=read(C18/'gains.csv').query("model=='Kepler' and t==1740").set_index(key)
ne=read(N18/'data/b_kepler_control_1740.csv').set_index(key)
ini=read(N18/'data/b_initial_pair_checks.csv').set_index(key)
diag=[];ref=[]
for i,s in centres.iterrows():
    pos=33*i;j=i//2*66
    x=(starts[pos]-np.array(center,float))/scale;r=x[:2];p=x[2:]
    gradient=2*float(A[pos])**2/.3*np.r_[r/norm(r)**3,p]
    v=unit((starts[j]-starts[j+33])/scale)
    g=norm(gradient);n=gradient/g;alpha=n@v;u=unit(v-alpha*n)
    b=centres.iloc[i^2].slope/g;w=np.r_[n[2:],-n[:2]];w=unit(w-w@n*n-w@u*u)
    assert abs(g-s.g)<1e-12 and abs(s.alpha-alpha)<1e-12 and abs(s.slope-gradient@v)<1e-12 and abs(b-s.swap_alpha)<1e-12
    for label,a in zip('ntw',[n,u,w]):assert norm(a-vector(s,label))<1e-12
    for z in pairs[pairs.center==i].itertuples():
        label=z.direction
        k=i,label,z.power;ip=z.plus//32;im=z.minus//32
        tangent=w if label in ['turn','turn0'] else u
        coeff=dict(direct=alpha,flat=0,flip=-alpha,swap=b,swaprev=-b,normal=1,turn=alpha,turn0=0)[label]
        theo=tangent*np.sqrt(1-coeff**2)+coeff*n
        assert norm(theo-vector(z,'v'))<1e-12
        h=norm(diff(starts[ip],starts[im]));gap=diff(end[ip],end[im])
        angle=norm(unit(diff(starts[ip],starts[im]))-theo)
        da=float(A[ip]-A[im]);dr=da-g*coeff*h
        slope=da/h
        assert abs(h-z.step)<1e-18 and abs(z.actual_da-da)<1e-17 and abs(da-ini.loc[k].actual_da_exact)<1e-16
        diag.append(dict(center=i,seed=s.seed,source=s.source,power=z.power,direction=label,h=h,err_dir=angle,da=da,da_error=abs(dr),slope=slope,target_slope=g*coeff,err_slope=abs(dr)/h))
        G=norm(gap)/h;mid=norm(diff(end[ip],end[pos])+diff(end[im],end[pos]))/norm(gap)
        ref.append(dict(center=i,seed=s.seed,source=s.source,power=z.power,direction=label,G=G,mid=mid,C_rel=abs(c.loc[k].G/G-1),N_rel=abs(ne.loc[k].G_kepler_1740/G-1)))
a=write('initial',diag);df=write('kepler',ref)
print(a[['err_dir','da_error','err_slope']].max());print(df[['C_rel','N_rel','mid']].max())
piv=df.pivot(index=['seed','source','power'],columns='direction',values='G')
print((piv['turn']/piv.direct).to_string());print((piv.turn0/piv.flat).to_string())
