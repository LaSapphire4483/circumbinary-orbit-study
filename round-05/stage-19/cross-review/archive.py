from support import *
bg=bg256()
# Correctly index the old per-lane [steps,bad,peak_e] and verify Neon rows independently.
ia=read(ND/'a_initial_bytes_audit.csv').set_index('job_id')
steps=[];arch=[];tr=[]
ed=read(ND/'a_n96_edges_and_rms.csv').set_index(['team','center','n','power','epoch'])
va=read(ND/'a_n96_trough_1729_1731.csv').set_index(['team','center','n','power','cadence_per_seg'])
for j,n in product([2,3],grids):
    for p,sg in [(0,0),(7,-1),(7,1),(8,-1),(8,1)]:
        id0=oldid(j,n,p,sg);aa=ia.loc[id0]
        y1=old('C',j,n,p,sg);y2=old('N',j,n,p,sg)
        assert same(y1[0],y2[0]) and same(y1[0],starts[aa.states_bin_row])
        one=geometry_guard(y1,bg);two=geometry_guard(y2,bg)
        assert aa.codex_guards==n*20 and aa.codex_steps==0 and aa.neon_guards==0 and aa.neon_steps==n*20
        steps.append(dict(job_id=id0,C_steps_printed=aa.codex_steps,C_flags_printed=aa.codex_guards,C_steps_correct=20*n,C_flags_correct=0,N_steps=20*n,N_flags=0,**{'C_'+k:v for k,v in one.items()},**{'N_'+k:v for k,v in two.items()}))
    for who,p in product('CN',[7,8]):
        q=refkey(j,n,who);h,u,resp,m1,m2=response(who,j,n,p);real=actual(who,j,n)
        windows={str(i):slice((i-1720)*256,(i-1720)*256+1)for i in [*range(1728,1735),1740]}
        for ep,s in dict(**windows,rms5120=slice(1,None)).items():
            vals=ed.loc[(who,j,n,p,ep)]
            g=rms(resp[s]);signal=g*h
            r=dict(h_actual=h,G=g,signal=signal,mid_sum_first=rms(m1[s])/signal,mid_sub_first=rms(m2[s])/signal,
                   G_actual=rms(real[s]),E=rms(resp[s]-real[s])/rms(real[s]))
            assert all(np.isclose(a,vals[k],rtol=2.e-13,atol=2.e-16)for k,a in r.items()),(r,vals)
            if ep!='rms5120':
                assert np.allclose(resp[s].ravel(),vals[['Rx','Ry','Rpx','Rpy']].values.astype(float),rtol=1e-13,atol=1.e-16)
            arch.append(dict(**q,power=p,epoch=ep,**r,order_diff=abs(r['mid_sum_first']-r['mid_sub_first'])))
        for m in (64,256):
            sl=slice(9*256,11*256+1,256//m)
            a=interval(mag(resp[sl]),m);d=interval(mag(real[sl]),m)
            row=va.loc[who,j,n,p,m]
            assert not a['censored'] and not d['censored']
            np.testing.assert_allclose([a['minimum'],a['Gmin'],a['Gleft'],a['Gright'],d['minimum'],d['Gmin']],[row.t_min,row.G_min,row.G_prev,row.G_next,row.actual_t_min,row.actual_G_min],rtol=1.e-12)
            tr.append(dict(**q,power=p,**a,actual_time=d['minimum'],actual_G=d['Gmin']))
save('A_telemetry',steps);save('A_troughs',tr);a=save('A_rescore',arch)
ng=read(ND/'a_n96_4cell_gates.csv').set_index(['team','center','epoch'])
v=[]
for (team,j,ep),d in a.groupby(['team','center','epoch']):
    assert len(d)==4
    r=d.G.max()/d.G.min();ms=d.mid_sum_first.max();mb=d.mid_sub_first.max();sg=d.signal.min();E=d.E.max()
    x=ng.loc[team,j,ep];ok=r<=1.1 and ms<=.1 and sg>1.e-12
    assert x.pass_4cell_common==ok and x.pass_closure_E_0p20==(E<=.2) and not x.mid_order_gate_flip
    assert ok==(r<=1.1 and mb<=.1 and sg>1.e-12)
    v.append(dict(team=team,**meta(j),epoch=ep,spread=r,mid_max=ms,mid_alt_max=mb,min_signal=sg,Emax=E,eligible=ok,closure=E<=.2))
g=save('A_gates',v)
print('Raw archivals',len(a),'troughs',len(tr),'gates',len(g),'max order diff',a.order_diff.max())
print(g[g.epoch.isin(['1730','1740','rms5120'])].to_string(index=False))
# Audit printed table cells, original and corrected, in both languages.
def cell(path,s,d):
    for i,line in enumerate(path.read_text().splitlines(),1):
        if not line.startswith('|'):continue
        parts=[a.strip().strip(chr(96))for a in line.strip('|').split('|')]
        if len(parts)==13 and parts[:2]==[s+'_C',d]:return i,float(parts[-1])
    raise ValueError((path,s,d))
fix=read(U/'cross-review/report_fixes.csv')
mr=read(ND/'a_16midpoints_audit.csv')
ar=[]
for r in mr.itertuples():
    j=0 if r.seed=='C128' else 2
    h,_,resp,m,sub=response('N',j,128000,8,r.direction)
    val=mag(m[-1])/(h*mag(resp[-1]))
    assert abs(val-r.raw_mid_sum_first)<1.e-15 and abs(val-r.s18_sealed_csv_mid)<1.e-15
    obs=dict(seed=r.seed,direction=r.direction,raw=val,correct=float(f'{val:.2e}'),requires_change=r.in_report_fixes)
    for lang in ('zh','en'):
        old_i,v=cell(U/f'neon/report.{lang}.md',r.seed,r.direction)
        new_i,w=cell(NE/f'corrections/stage18.report.{lang}.md',r.seed,r.direction)
        obs.update({lang+'_old_line':old_i,lang+'_old':v,lang+'_new_line':new_i,lang+'_new':w})
        assert (v!=w)==r.in_report_fixes and w==obs['correct'],obs
        if r.in_report_fixes:
            x=fix[(fix.seed==r.seed)&(fix.direction==r.direction)].iloc[0]
            assert old_i==x[lang+'_line'] and w==x.replacement
    ar.append(obs)
print('Cells both languages',len(ar),'changes',save('A_midpoints',ar).requires_change.sum())
for path in sorted((NE/'corrections').glob('*.md')):
    lang=path.name
    links=re.findall(r'\]\(([^)]+)\)',path.read_text())
    bad=[]
    for l in links:
        if l.startswith(('https:','#')):continue
        q=(NE/'corrections'/l.split('#')[0]).resolve()
        if not q.exists() and not (F/q.relative_to(NE.parents[1])).exists():bad.append(l)
    print(lang,'relative links',len(links),'broken',bad)
# Stage 18 audit tables are already sealed and verified, inspect associated revisions.
x=read(U/'cross-review/history.csv');x=x[(x.team=='N')&(x.points==256)]
b=read(ND/'a_base_dense_angles_aligned.csv').set_index('job_id')
print('Stage 18 aligned',x.groupby('quantity').peak.max())
for row in x.itertuples():
    assert abs(row.peak-b.loc[row.id,'peak_abs_th_'+('can' if row.quantity=='canonical' else 'phys')+'_256_deg'])<1e-6
z=read(U/'cross-review/matrix_check.csv').query("team=='N' and power==8")
print('64 cells',len(z),z.err_planned.min(),z.err_planned.max())
