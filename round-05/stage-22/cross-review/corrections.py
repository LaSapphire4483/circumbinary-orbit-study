"""Check corrected bilingual copies against original documents, counts and independent old data."""
from compare import *
import re,difflib,subprocess,hashlib,csv
V,PRE,ROOT,OLD,BARE=[Path(os.environ[k]) for k in ['V','N21','P','U','NR']]
corr=N/'corrections'
out=[]
def add(tag,res,num,src):
    out.append(dict(item=tag,passed=bool(res),number=num,source=src))
def chk():
    for st in (20,21):
        diff=rd(corr/f'stage{st}_report_line_diffs.csv').fillna('')
        for lang in ('zh','en'):
            name=f'stage{st}.report.{lang}.md';a=PRE/f'report.{lang}.md' if st==21 else PRE/'corrections'/name
            b=corr/name;s=b.read_text();before=a.read_text().splitlines();after=s.splitlines()
            edits=[]
            for op,i,j,k,l in difflib.SequenceMatcher(None,before,after).get_opcodes():
                if op!='equal':
                    edits.append([op,f'{i+1}-{j}' if i!=j else str(i+1),f'{k+1}-{l}' if k!=l else str(k+1),' || '.join(before[i:j])[:400],' || '.join(after[k:l])[:400]])
            given=diff[diff.file==name].drop(columns='file').astype(str).values.tolist()
            add(name+' diff',given==edits,len(edits),a.name)
            if st==20:
                ok='37.956 → 39.416 → 64.651' in s and '37.956 → 39.414 → 64.650' in s and ('0.01782' if lang=='zh' else '0.01744') in after[22]
                add(name+' N96 amplitudes and upper bound',ok,2,'a3_s20_prose_n96_and_bounds.csv')
            else:
                add(name+' old verdict scoped',all(i in s for i in ['4/33','5/33','0.848%','13.197%','11.718%','0.697%','P-B2c','r16','r32']),1,'A_crossings.csv and A_four.csv')
                bad=[line for line in after if ('j1_w−' in line or 'j1_w-' in line) and '1.0000' in line]
                add(name+' unqualified comparisons removed',not bad,len(bad),'tables 4.1, 4.2')
                add(name+' timestamps match RK stages',all(i in s for i in ['1726.698168','1727.270749','1726.654566']),3,'guard_times.csv')
    links=[]
    for p in N.rglob('*.md'):
        s=p.read_text()
        controls=[f'{i+1}:U+{ord(c):04X}'for i,line in enumerate(s.split('\n'))for c in line if ord(c)<32 and c!='\t']
        if controls:add(str(p.relative_to(N))+' valid typesetting',False,len(controls),' '.join(controls))
        for num,l in enumerate(s.splitlines(),1):
            for link in re.findall(r'\]\(([^ )]+)\)',l):
                if link.startswith(('http:','https:','#')):continue
                path=Path(os.path.normpath('round-05/stage-22/neon'/p.relative_to(N).parent/link.split('#')[0]))
                if str(path).startswith('round-05/stage-22/neon'):
                    rel=path.relative_to('round-05/stage-22/neon')
                    ok=(N/rel).exists() or any(f.endswith('/'+str(rel))for f in inv)
                else:ok=(ROOT/path).exists() or (Path(os.environ['R'])/path).exists()
                links.append(dict(file=str(p.relative_to(N)),line=num,link=link,target=str(path),ok=ok))
    links=pd.DataFrame(links);put(links,'A_links')
    print('links',len(links),links.ok.sum(),links[~links.ok].head().to_string(index=False))
    a=src('a3_s20_prose_n96_and_bounds');old=rd(V/'A_prose.csv')
    t=a[a['check']=='N96_1740_a1'].merge(old[old.lang=='zh'],left_on=['provider','arm'],right_on=[old[old.lang=='zh'].center.map({2:'C',3:'N'}),'model'])
    assert len(t)==6 and (t.exact_value-t.true).abs().max()<1e-10
    t=a[a.history=='C128']
    for v,bound in [(t,.01782),(t[t.arm=='L05'],.01744)]:add('C128 upper '+str(bound),v.exact_value.max()<=bound,v.exact_value.max(),'a3_s20_prose_n96_and_bounds.csv')
    p=src('a3_preflight_original_vs_amended');v=rd(V/'B_probe.csv');w=p.merge(v[v.frozen],on=['id','lam'],suffixes=['','_prior'])
    assert len(w)==18
    for key,alias,tol in [('rhs','rhs',1e-14),('jac','J',1e-14),('sym','sym',1e-13)]:
        for name in ('abs','rel'):
            a=w[key+'_'+name];b=w[alias+'_'+name+('' if alias!=key else '_prior')]
            add(key+' '+name,((a>tol)==(b>tol)).all(),(a>tol).sum(),'B_probe.csv')
    u=src('a3_cross_and_same_version_audit');v=rd(W/'old/B_repeat.csv');v=v[v.team=='N']
    u1=u[u.comparison_type.str.startswith('cross')].merge(v,on=['id','arm','n'])
    u2=u[u.comparison_type.str.startswith('same')]
    add('cross-version',len(u1)==12 and (u1.D_rel-u1.Drel).abs().max()<1e-17,len(u1),'B_repeat.csv')
    add('same version',(u2.xi_diff_bits==0).all() and len(u2)==8 and rd(V/'posthoc_guard_control.csv').query('control!="guard"').bits_different.eq(0).all(),len(u2),'posthoc_guard_control.csv')
    v=rd(V/'B_anchors.csv');a=src('a3_endpoint_highword_audit')
    add('anchor audit',len(v)==len(a)==20 and (v.dr-a.max_body_pos_diff).abs().max()<1e-14 and (v.dp-a.max_body_vel_diff).abs().max()<1e-14,len(a),'B_anchors.csv')
    p=src('a3_endpoint_projection_diff');u=rd(V/'B_projection.csv')
    add('no phase class change',not p.class_changed.any() and not u.flip.any(),p[['d_phaseA','d_phaseB']].abs().max().max(),'B_projection.csv')
    old=rd(V/'seals.csv');a=src('a3_seal_cache_audit').merge(old,left_on='seal_file',right_on='seal')
    add('archived items',(a.tracked_in_git==a.verified).all() and len(a)==4,a.missing_from_git_count.sum(),'seals.csv Stage 21')
    g=src('a3_j1wm_guard_and_spread');h=rd(W/'old/B_peaks.csv');k=rd(W/'old/B_distances.csv')
    guard=rd(V/'posthoc_guard_control.csv');own=rd(OLD/'tests/guard.csv').iloc[0]
    values=[]
    for r in g.itertuples():
        j=r.team[0];v=h[(h.comparison==j)&(h.id==r.id)&(h.arm==r.arm)].iloc[0]
        d=k[(k.comparison==j)&(k.id==r.id)&(k.arm==r.arm)&(k.window==str(r.common_complete_seg))].iloc[0]
        assert v.D10pct==r.first_grid_D_rel_gt_0p10_time and abs(d.Drel-r.grid_D_rel_at_common_end)<max(1,d.Drel)*1e-13
        if not r.failed_step_in_seg:continue
        s=guard[(guard.control=='guard')&(guard.n==r.n)].iloc[0]if j=='N' else own
        f=s.local_i if j=='N' else s.completed;assert r.failed_step_in_seg==int(f+1) and s.e>.44
        start=r.last_complete_seg+float(f)/r.n
        values.append(dict(team=j,n=r.n,stage_time=s.time,step_start=start,step_end=start+1/r.n,midpoint=start+.5/r.n,reported_approx=r.trigger_time_seg_approx,ecc=s.e,failed_step=f+1,common=r.common_complete_seg))
    put(pd.DataFrame(values),'guard_times');add('guard and spread',True,len(g),'B_distances.csv and B_peaks.csv')
    t=pd.DataFrame(out);put(t,'A_corrections');print(t[['item','passed','number']].to_string(index=False))
if __name__=='__main__':
    inv=rd('inventory.csv').path.tolist()
    chk()
