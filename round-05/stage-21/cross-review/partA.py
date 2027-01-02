"""Re-evaluate the two paths directly, including both signed source arrays and all boundaries."""
from raw import *
from itertools import product
F20=T/'cross-review'
def size(x):return np.sqrt(np.sum(x*x,dtype=np.longdouble))
def signals():
    result=[];check=[]
    src=read(N/'data/a1_twopath_rescore_all.csv').set_index(['impl','center','n','window','r'])
    for j,n,team in product(range(4),[96000,128000],'CN'):
        tag=f'j{j}_ref';z,normal,t,v=get(tag);alpha=float.fromhex(starts[tag].alpha_hex)
        channels=[]
        for a in ['r00','r32']:
            m=readraw(team,tag,n,a,True)[1]
            channels.append([m@t*np.sqrt(1-alpha*alpha),(m@normal)*alpha])
        if team=='C':
            with np.load(T/f'codex/raw/pair_{j}_{n}.npz')as f:
                s=np.concatenate([f['initial'][72:].reshape(1,2,2,2,4),f['split'].reshape(-1,2,2,2,4)])/units
        else:
            with np.load(T/f"neon/data/twopath/twopath_{seed(j)}_{meta(j)['source']}_{n}.npz")as f:
                d=f['dense_48'].reshape(5120,48);e=f['edges_80']
                assert same(d[255::256,16:],e[1:,48:])
                for k,c in product(range(2),range(2)):
                    vec=d[:,k*8+c*4:k*8+c*4+4]
                    assert rel(vec,channels[k][c][1:])<1e-11
                    channels[k][c][1:]=vec
                s=np.concatenate([e[:1,48:],d[:,16:]]).reshape(-1,2,2,2,4)
        for win,sl in W.items():
            u=[[w[sl].astype(np.longdouble) for w in z1] for z1 in channels]
            q=[np.log(size(a)/size(b)) for a,b in u];rho=[size(a+b)/(size(a)+size(b))for a,b in u]
            for path in (0,1):
                cr=[];cancel=[];closure=[]
                for c in (0,1):
                    a,b=u[0][c],u[1][c];aa,bb=size(a),size(b)
                    E,V=[s[sl,path,c,r].astype(np.longdouble)for r in (0,1)]
                    weight=(np.log1p((bb-aa)/aa)/(bb-aa) if bb!=aa else 1/aa)/(bb+aa)
                    cr.append([np.sum((a+b)*f)*weight for f in [E,V]])
                    cancel.append(100*(1-size(b-a)/(size(E)+size(V)))if size(E)+size(V)>1e-12 else np.nan)
                    closure.append(size(E+V-(b-a))/max(aa,bb))
                e,p=np.subtract(*cr);net=q[1]-q[0]
                pct=100*(1-abs(e+p)/(abs(e)+abs(p))) if abs(e)+abs(p)>0 else np.nan
                dom='small'if abs(net)<.001 else ('P'if abs(p)>=2*abs(e)and net*p>0 else 'E'if abs(e)>=2*abs(p)and net*e>0 else 'mixed')
                row=dict(team=team,center=j,n=n,window=win,r=path)
                x=dict(dq_E=e,dq_P=p,dq_net=net,vec_closure_max=max(closure),scal_closure_abs=abs(e+p-net),proj_cancel_pct=pct,vec_cancel_A_pct=cancel[0],vec_cancel_B_pct=cancel[1],rho0=rho[0],rho1=rho[1],q0=q[0],q1=q[1])
                result.append(dict(**row,**{k:float(v)for k,v in x.items()},dom=dom))
                for name in ([win] if win in four else [])+(['edge_'+win] if win.isnumeric()else []):
                    rec=src.loc[('Codex'if team=='C'else 'Neon',j,n,name,path)]
                    check.append(dict(**row,reported=name,dom_match=dom==rec.dom_2x,**{k:abs(float(v)-rec[k])for k,v in x.items()}))
    m=save('A_budget',result);b=save('A_numeric',check)
    assert len(b)==len(src) and b.dom_match.all()
    print('Neon vs fresh absolute errors',b[['dq_E','dq_P','dq_net','rho1','proj_cancel_pct']].max().to_dict())
    print('closures',m[['vec_closure_max','scal_closure_abs']].max().to_dict())
    rows=[]
    for (team,j,win),a in m.groupby(['team','center','window']):
        def sign(a,b,t):
            if a==b==0:return 0
            return int(np.sign(b)) if a*b>0 and abs(b)>max(1e-12,5*t,5*abs(a-b)) else np.nan
        z=dict(team=team,center=j,window=win)
        for r in [0,1]:
            v,h=list(a[a.r==r].sort_values('n').itertuples())
            for g in ['E','P']:
                x,y=getattr(v,'dq_'+g),getattr(h,'dq_'+g)
                z[g+str(r)]=y;z[g+str(r)+'sign']=sign(x,y,h.scal_closure_abs)
            z['dom'+str(r)]=h.dom;z['cancel'+str(r)]=h.proj_cancel_pct
            z['opposite'+str(r)]=z['E'+str(r)+'sign']*z['P'+str(r)+'sign']<0
        for g in ['E','P']:z[g+'flip']=z[g+'0sign']*z[g+'1sign']<0
        z['both']=z['Eflip']and z['Pflip'];rows.append(z)
    x=save('A_sign',rows)
    for name,s in [('primary4',x[x.window.isin(four)]),('nonzero boundaries',x[x.window.str.isnumeric()&(x.window!='1720')])]:
        print(name,s.groupby('team')[['Eflip','Pflip','both','opposite0','opposite1']].sum().to_dict(), 'below 99.9',s.assign(cnt=(s.cancel0<99.9).astype(int)+(s.cancel1<99.9).astype(int)).groupby('team').cnt.sum().to_dict())
    print(x[(x.center==0)&(x.window=='1740')].to_string(index=False))
def apsides():
    a=read(N/'data/a3_orbital_phase_verify.csv')
    b=read(F20/'posthoc_phase.csv').query("team=='C'")
    m=a.merge(b,on=['center','n','rate','role'],suffixes=('','_old'))
    assert len(m)==len(a) and (m.i==m.i_old).all()
    print('apsides',len(m),abs(m.r_AU-m.r).max(),abs(m.days_from_apo+m.apo_days_from_feature).max(),abs(m.days_from_peri+m.peri_days_from_feature).max())
    rows=[]
    for j,n in product([2,3],[96000,128000]):
        with np.load(T/f'codex/raw/pair_{j}_{n}.npz')as f:x=f['common'][:,:16]
        bg=np.empty((64001,3,4));bg[0]=anchors[9]
        for idx in [0,1]:
            g=grid(1729+idx);data=bg[1+idx*32000:1+(idx+1)*32000]
            L.anchors(address(g),32000,address(data));data[-1]=anchors[10+idx]
        r=norm(x[:,:2]-bg[:,:2,:2].mean(1));G=norm(x[:,12:16])
        def minima(y):return 1+np.flatnonzero((y[1:-1]<y[2:])&(y[1:-1]<y[:-2]))
        p,o=minima(r),minima(-r)
        for label,idx in [('valley',minima(G)),('peak',minima(-G))]:
            ok=(idx>min(p.min(),o.min()))&(idx<max(p.max(),o.max()))
            for crop in [False,True]:
                h=idx[ok]if crop else idx
                count=lambda v:abs(h[:,None]-v).min(1)
                rows.append(dict(center=j,n=n,event=label,crop=crop,total=len(h),closer=sum(count(o)<count(p))if label=='valley'else sum(count(p)<count(o)),removed=','.join(map(str,idx[~ok]))if crop else ''))
    y=save('A_apsides',rows);print(y.query('n==128000').to_string(index=False))
if __name__=='__main__':signals();apsides()
