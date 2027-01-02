"""Pointwise gates and independent post-seal comparisons, including reported tables."""
from raw import *
from native import k21,p
g=read('B_raw.csv');cost=read('B_distances.csv');qual=read('B_quality.csv')
def put(name,rows):return save(name,rows)
def cutoff(x,y):return int(np.sign(y)) if x*y>0 and abs(y)>max(1e-6,5*abs(x-y))else 0
def detail():
    mkeys=['id','arm','window','frame']
    u=g.set_index(['team','n']+mkeys)
    v=cost.set_index(['comparison','id','arm','window'])
    metrics=['q','rho','G','dev','pA','pB','la','lb','length_sq','angle_sq']
    rows=[];dx={};events=[]
    for k,x in g.groupby(mkeys):
        i,a,w,f=k;data=dict(zip(mkeys,k))
        if len(x)!=4:
            rows.append(dict(**data,status='censored'));continue
        for team in ('C','N'):
            s,t=[u.loc[(team,n)+k]for n in (96000,128000)]
            r=v.loc[(team,i,a,w)]
            data.update({team+'_'+z:t[z]for z in metrics+['near','phase_ok']})
            ok=s.near==t.near and s.phase_ok==t.phase_ok and max(s.col,t.col)<=.01 and r.Drel<=.10
            data.update({team+'_valid':ok,team+'_grid':r.Drel,team+'_col':max(s.col,t.col),team+'_class_resolved':bool(cutoff(s.rho-.02,t.rho-.02))})
            for z in metrics:data[team+'_dgrid_'+z]=abs(s[z]-t[z])
        data['same_class']=data['C_near']==data['N_near']and data['C_phase_ok']==data['N_phase_ok']
        for n in [96000,128000]:
            d=v.loc[(str(n),i,a,w)]
            data['Drel'+str(n)]=d.Drel;data['absY'+str(n)]=d.state
        for z in metrics:
            d=data['N_'+z]-data['C_'+z];data['diff_'+z]=d
            if z in ['G','la','lb']:data['rel_'+z]=abs(d)/data['C_'+z]
        data['status']='invalid'if not(data['C_valid']and data['N_valid'])else 'class_diff' if not data['same_class'] else 'ok'
        rows.append(data)
    m=put('B_pairs',rows);b=m[(m.frame=='carry')&m.window.isin(four)];print(b.groupby(['window','status']).size().to_string())
    s=b[b.status=='ok'];print('joint maxima',s[['diff_q','diff_rho','diff_dev','diff_pA','diff_pB','rel_G','Drel128000','Drel96000','C_grid','N_grid']].abs().max().to_dict())
    print('All reference',s[s.id.str.endswith('ref')][['diff_q','diff_rho','rel_G','Drel128000']].abs().max().to_dict())
    print('Top',s.nlargest(3,'Drel128000')[['id','arm','window','diff_q','diff_rho','rel_G','Drel128000']].to_string(index=False))
    print('bad',m[(m.status!='ok')&~(m.id=='j1_w-')].groupby(['frame','status']).size())
    return m
def check_saved():
    a=g[g.team=='N'];tab=read(N/'data/b_metrics_all.csv')
    b=read(N/'data/b_edges_all.csv').rename(columns={'epoch':'window'});b['window']=b.window.astype(str)
    h=read(P/'observations.csv')
    logs=[]
    def bench(tag,df,field,pre=''):
        for name,other in field.items():
            x=df[name].astype(float);y=df[pre+other].astype(float)
            dif=abs(x-y);worst=dif/(1+abs(x));j=worst.idxmax()
            logs.append(dict(group=tag,field=name,count=len(x),abs_diff=dif.max(),scaled=worst.max(),where=str(df.loc[j,'run'])+'_'+str(df.loc[j,'window'])))
    for frame,pre in [('carry',''),('fixed','ctrl_')]:
        f=a[a.frame==frame]
        v=f.merge(tab[tab.status=='completed'],on=['run','window'],suffixes=('','_orig'),validate='1:1')
        assert len(v)==536
        fields={'la':'a1','lb':'b1','G':'G_D','q':'q','rho':'rho','dev':'delta_deg','pA':'proj2_A','pB':'proj2_B','near':'rho_le_0p02','phase_ok':'phase_dom_ge_0p90'}
        fields={k:pre+q+('_orig'if pre+q in f.columns else '')for k,q in fields.items()}
        bench('Neon_'+frame,v,fields)
        if frame=='carry':
            e=f.merge(b,on=['run','window'],suffixes=('','_orig'),validate='1:1')
            assert len(e)==len(b)
            bench('Neon_edges',e,{'q':'q_orig','rho':'rho_orig','G':'G_D','la':'a1','lb':'b1'})
    c=g[g.team=='C'].merge(h.rename(columns={'kind':'frame'}),on=['id','arm','n','window','frame'],suffixes=('','_orig'),validate='1:1')
    assert len(c)==len(h)
    bench('Codex',c,{n:n+'_orig'for n in ['q','rho','la','lb','G','dev','near','phase_ok']}|{'pA':'phaseA','pB':'phaseB'})
    u=put('B_recomputed',logs)
    print('vs tables',u.groupby('group').scaled.max().to_dict())
def anchor():
    bg=bg256();epN=bg.copy();ah=[]
    for s in range(20):
        h=256*(s+1);gg=grid(s+1720)
        k21.probe_ep_double_s21(p(gg),256,ct.c_double(0.),256,p(epN[h]))
        d=epN[h]-bg[h];dc=d[:2].mean(0)
        ah.append(dict(edge=1721+s,dr=abs(d[:,:2]).max(),dp=abs(d[:,2:]).max(),cm_dr=abs(dc[:2]).max(),cm_dp=abs(dc[2:]).max()))
    w=put('B_anchors',ah);print('anchor deviation',w.max().to_dict())
    table=read(N/'data/b_metrics_all.csv').set_index(['run','window'])
    ph=[]
    for row in plan.itertuples():
        i=row.id;y,M,d=readraw('N',i,row.n,row.arm)
        if len(y)<5121:continue
        def direction(back):
            u=(y-back[:,:2].mean(axis=1))/units
            z=np.c_[u[:,2:],-u[:,:2]/norm(u[:,:2])[:,None]**3]
            return z/norm(z)[:,None]
        ca=direction(bg);ne=direction(epN)
        _,n,t,v=get(i);o=get(i[:2]+'_ref')[3]
        for k,r in [('carry',t),('fixed',o-n*(o@n))]:
            aa,bb=M@r,M@n
            for win in four:
                s=W[win];test=table.loc[(row.run,win)];pref='ctrl_'if k=='fixed'else ''
                proj=lambda b,a:size(np.sum(a[s]*b[s],axis=1))**2/size(a[s])**2
                u,h=proj(ca,aa),proj(ca,bb);x,l=proj(ne,aa),proj(ne,bb)
                w,z=test[pref+'proj2_A'],test[pref+'proj2_B']
                ph.append(dict(run=row.run,frame=k,window=win,A_anchor=u,B_anchor=h,A_eval=x,B_eval=l,A_orig=w,B_orig=z,
                               anchor_dev=max(abs(w-u),abs(z-h)),eval_dev=max(abs(w-x),abs(z-l)),flip=(min(w,z)>=.9)!=(min(u,h)>=.9)))
    ss=put('B_projection',ph);print('Anchor vs reported',ss.anchor_dev.max(),'Native vs reported',ss.eval_dev.max(),'changed',ss.flip.sum())
if __name__=='__main__':detail();check_saved();anchor()
