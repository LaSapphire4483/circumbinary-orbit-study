from check import *
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
def model(tag):
    c=config(tag); name='B3_heavy' if tag=='B3' else tag
    e,g=np.asarray([(float(r['e_free']),float(r['w_4b'])) for r in read('nonlinearity_curve') if r['system_label'].startswith(name) and r['disrupted']=='False']).T
    fit=PchipInterpolator(np.r_[0,e*e],np.r_[np.polyfit(e[:3]**2,g[:3],1)[1],g])
    w=c['w_lib_ref']/2;n=np.sqrt(mu*1.03/c['a_out']**3)
    T=c['t_end'];a=c['dlnw_dlnab_4b'];k=a/c['tau_ab_4b_cal']
    scale=(c['a_b0_4b_cal']/c['ab_res_4b_mean'])**a
    return c,e,g,fit,w,n,T,k,scale
def bound(tag):
    c,e,g,fit,w,n,T,k,scale=model(tag)
    peak=max(g.max(),fit(0)); m=peak*scale;D=n-1.2*w
    assert k<0 and D>0 and m>D
    star=np.log(D/m)/k
    def turns(t0,t):
        return (D*(t-t0)-m*np.exp(k*t0)*np.expm1(k*(t-t0))/k)/np.pi
    at1=brentq(lambda t:turns(star,t)-1,star,T) if T>star and turns(star,T)>1 else ''
    return dict(tag=tag,T=T,W=w,nk=n,e_peak=e[np.argmax(g)],g_ref_max=peak,g_end_max=m*np.exp(k*T),end_bound_W=(m*np.exp(k*T)-D)/w,zero_yr=star if star<=T else '',first_turn_by_yr=at1,turns_after_zero=turns(min(T,star),T),turns_final20=turns(min(T,max(star,.8*T)),T))
def compare():
    out=[]
    for tag in ['B3','I2','I1']:
        lab='B3_heavy' if tag=='B3' else tag
        if tag=='B3': rows=[r for r in read('paired_16_original') if r['case_id'].startswith(lab)]
        else: rows=[r for r in read('independent_points') if r['system_label'].startswith(lab)]
        ode=[r for r in read('higher_order_ode') if r['system_label'].startswith(lab) and r['ode_model']=='empirical_w4b']
        for i in range(16):
            d,q,h=([r for r in arr if int(r['phase_idx'])==i and r.get('model_tag','').startswith(f)] for arr,f in [(rows,'4b_mean_exactcal'),(rows,'ode_quad'),(ode,'')])
            assert len(d)==len(q)==len(h)==1
            a=np.degrees(angles(tag,i))
            assert all(abs(float(r[0]['theta0_deg'])-a[0])<1.e-8 for r in [d,q,h])
            out.append(dict(tag=tag,i=i,theta=a[0],lambda_out=a[1],lambda_b=a[2],M_p=a[3],Nbody=d[0]['outcome'],quad=q[0]['outcome'],emp=h[0]['outcome'],Nbody_e_max=d[0]['e_max'],emp_e_max=h[0]['e_max']))
    write('archived_pairs',out)
def replay():
    c,e,g,fit,w,n,T,k,scale=model('I2')
    rows=sorted([r for r in read('higher_order_ode') if r['system_label'].startswith('I2') and r['ode_model']=='empirical_w4b'],key=lambda r:int(r['phase_idx']))
    def rhs(t,y):
        e2=np.exp(2*y[::2]);r=np.sqrt(1-e2);ang=y[1::2]
        return np.column_stack((w*r*np.sin(ang),2*(scale*np.exp(k*t)*fit(e2)-n+w*r*(.2+np.cos(ang))))).ravel()
    y0=np.array([[np.log(c['e0']),np.radians(float(x['theta0_deg']))] for x in rows]).ravel()
    out=[]
    for h in (6,3):
        u=solve_ivp(rhs,[0,T],y0,method='DOP853',max_step=h,rtol=1e-10,atol=1e-12,dense_output=True)
        assert u.success
        t=np.linspace(0,T,50001);y=u.sol(t)
        for i,x in enumerate(rows):
            et=np.exp(y[2*i]);th=y[2*i+1,t>=.8*T]
            out.append(dict(step=h,phase=i,emax=max(et),efinal=et[-1],diff_end=et[-1]-float(x['e_final']),late_range_turns=np.ptp(th)/(2*np.pi)))
        print('unclipped',h,max(r['emax'] for r in out if r['step']==h),max(abs(r['diff_end']) for r in out if r['step']==h),min(r['late_range_turns'] for r in out if r['step']==h))
        if h==3:np.savez_compressed('data/ode.npz',t=t[::10],theta=y[1::2,::10],e=np.exp(y[::2,::10]))
    write('ode_replay',out)
def diagnostics():
    def fromfile(stem):
        with open('data/'+stem+'.csv') as f:return list(csv.DictReader(f))
    rows=fromfile('shadows');summ=fromfile('summary')
    out=[]
    for r in summ:
        key=r['key'];t,q=load(key)
        late=t>.8*t[-1];bc=q[:,:2].mean(axis=1)
        z=vec(q[:,2]-bc)*np.exp(-1j*meanlong(q[:,3]-bc))
        sm=gaussian_filter1d(z,30)
        th=np.unwrap(np.angle(sm[late]**2));d=np.diff(th[::30])
        raw=np.unwrap(np.angle(z[late]**2))
        a=next(x for x in rows if x['key']==key and x['ias']=='False' and float(x['frac'])==1)
        slope_reversals=int(np.sum(d[1:]*d[:-1]<0))
        lock=float(r['span'])<320 and int(r['rev'])>0
        pass2=lock and abs(float(a['offset_W']))<=3 and float(a['margin_W'])>5 and float(a['err_W'])<=.25
        c=config(key.split('_')[0])
        assert abs(t[-1]-c['t_end'])<.01
        out.append(dict(key=key,lock=lock,span=round(float(r['span']),2),smoothed_rev=slope_reversals,largest_step_deg=np.degrees(max(abs(np.diff(raw)))),emin_late=min(abs(z[late])),e_long=a['e_free'],margin=a['margin_W'],offset=a['offset_W'],H2=pass2 if key.startswith('I2') else 'NA'))
    write('decisions',out)
    late=[x for x in rows if x['key'].startswith('I2') and x['ias']=='False' and float(x['frac'])>=.9]
    for s in [late,[x for x in late if float(x['e_free'])<=.2]]:
        print('late',len(s),'margin range',min(float(x['margin_W']) for x in s),max(float(x['margin_W']) for x in s),'within 3',sum(abs(float(x['offset_W']))<=3 for x in s))
    print('max err',max(float(x['err_W']) for x in rows))
if __name__=='__main__':
    compare();bounds=list(map(bound,['B3','I2','I1']));write('bounds',bounds)
    print(*bounds,sep='\n')
    diagnostics();replay()
