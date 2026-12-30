"""Independent S18 state checks, S19 timing and S20 errata audit."""
from common import *
import re
tr=fix('a_telemetry_fixed').set_index('job_id')
fd=fix('b1_1740_fd_vs_D_fixed')
epic=fix('b2_episodes_full');tim=fix('b2_timing_rho002_fixed')
rat=fix('b3_intervention_ratios_fixed')
def load18(j,n,amp=0,sign=0):
    kind='direct'if amp else 'base'
    path=f"{seed(j)}_{meta(j)['source']}_{kind}_{amp}_{sign}_{n}"
    with np.load(V18/'codex/data'/f"{'direct'+str(j) if amp else 'base'}_{n}.npz")as z:
        ix=list(z['ids']).index(path);c=z['edges'][:,ix];stats=z['stats'][:,ix];row=int(z['rows'][ix])
        assert same(c[0],starts[row])
    with np.load(V18/'neon/data/states'/f'{path}.npz')as z:
        u=z['planet_edges'];assert same(c[0],u[0])
        if j>=2:
            r=tr.loc[path]
            assert stats[:,0].sum()==r.C_steps_fixed==r.N_steps==int(z['total_steps'])==20*n
            assert stats[:,1].sum()==int(z['total_guards'])==r.C_guards_fixed==r.N_guards==0
            assert abs(stats[:,2].max()-r.C_peak_e)<1.e-15
            jobs.append(dict(**lab(j,n),job=path,steps=r.C_steps_fixed,guard=r.C_guards_fixed,epeak=r.C_peak_e))
    return {'C':c,'N':u}
def parse(s):return []if pd.isna(s)else [float(z)for z in s.split(';')]
def check():
    for j,n in product(range(4),grids):
        key=lab(j,n);load18(j,n)
        with np.load(C19(j,n))as z:
            u=z['samples'][-1,-1];colC=u[5]/units;matC=(u[1:5]/units).T
        for power in (7,8):
            plus=load18(j,n,power,1);minus=load18(j,n,power,-1)
            a=(plus['C'][0]-minus['C'][0])/units;h=mag(a)
            for team in 'CN':
                if team=='N':
                    with np.load(N19(j,n))as z:D=z['xi_edges'][-1];M=z['M_edges'][-1]
                else:D,M=colC,matC
                estimate=(plus[team][-1]-minus[team][-1])/units/h
                val=mag(estimate);target=mag(D);s=abs(val-target)/target*100
                r=fd[(fd.impl==team)&(fd.center==j)&(fd.n==n)&(fd.power==power)].iloc[0]
                out=dict(**key,team=team,power=power,h=h,Gfd=val,Gcol=target,Greal=mag(M@(a/h)),diff_pct=s,vector_pct=rel(estimate,D)*100,
                         err_pct=abs(s-r.rel_G_fd_vs_D_pct),err_col=abs(target-r.G_D),err_real=abs(mag(M@(a/h))-r.G_Mvreal))
                assert out['err_pct']<1.e-10 and out['err_real']<1e-9
                fin.append(out)
        values=[]
        for k,name in [(0,'Y'),(2,'Yminus10')]:
            with np.load(N19(j,n,k))as z:
                M=z['M_dense'].reshape(-1,4,4);D=z['xi_dense'].reshape(-1,4)
            a,b=ab(M,j);v=a+b;rho=mag(v)/(mag(a)+mag(b));values.append([mag(D[-1]),mag(v[-1]),size(D[-1280:]),size(v[-1280:])])
            inside=np.r_[False,rho<=.02,False];ix=np.diff(inside.astype(int))
            beg=np.flatnonzero(ix==1)+1;end=np.flatnonzero(ix==-1)
            row=tim[(tim.center==j)&(tim.n==n)&(tim.model==name)&(tim.cadence=='dense_256')].iloc[0]
            ep=epic[(epic.center==j)&(epic.n==n)&(epic.model==name)&(epic.cadence=='dense_256')]
            assert np.array_equal(beg-1,ep.start_idx)and np.array_equal(end-1,ep.end_idx) and np.array_equal(1720+beg/256,ep.t_start) and np.array_equal(1720+end/256,ep.t_end),(j,n,name,beg[:5],end[:5],ep.start_idx.values[:5],ep.end_idx.values[:5],len(beg),len(ep))
            assert np.array_equal((end-beg)/256,ep.dur_last_minus_first_segs)and np.array_equal((end-beg+1)/256,ep.dur_count_times_dt_segs)
            exits=end[end<5120]+1;reent=beg[1:]
            assert (len(exits),len(reent))==(row.n_exits_actual,row.n_reentries_actual)
            assert np.array_equal(1720+exits/256,parse(row.exits_t_full))and np.array_equal(1720+reent/256,parse(row.reentries_t_full))
            assert np.array_equal(end==5120,ep.censoring=='right_censored')
            longest=max(end-beg+1,default=0)
            events.append(dict(**key,model=name,intervals=len(beg),exits=len(exits),returns=len(reent),right_censored=bool(inside[-2]),longest=longest,diff_segs=max(0,longest-1)/256,count_segs=longest/256))
        v=np.divide(values[1],values[0]);r=rat[(rat.center==j)&(rat.n==n)].iloc[0]
        err=max(abs(v-[r.ratio_D_1740,r.ratio_AB_1740,r.ratio_D_late,r.ratio_AB_late]))
        assert err<1e-8
        ratios.append(dict(**key,ratio_D=v[0],ratio_AB=v[1],difference=abs(v[0]-v[1]),late_D=v[2],late_AB=v[3],err=err))
    assert len(jobs)==20 and len(fin)==32 and len(ratios)==8
    save('A_steps',jobs);f=save('A_finite',fin);e=save('A_events',events);r=save('A_ratios',ratios)
    print('finite maxima',f.groupby(['seed','team','n']).diff_pct.max().to_dict(),'max delta',f.err_pct.max())
    print('episodes',e.intervals.sum(),'exits',e.exits.sum(),'returns',e.returns.sum(),'ratios',r.difference.max(),'err',r.err.max())
def reports():
    folder=N/'corrections';rows=[];table=fix('link_audit')
    for p in sorted(folder.glob('*.md')):
        content=p.read_text().splitlines()
        links=[(i+1,t)for i,l in enumerate(content)for t in re.findall(r'\]\(([^)]+)\)',l)]
        missing=[];mismatches=[];changes=0
        for i,url in links:
            pp=(p.parent/url.split('#')[0]).resolve()
            rel=pp.relative_to(N.parents[2])
            if not pp.exists()and not (R/rel).exists():missing.append(url)
        listed=table[table.source_file==p.name]
        if '.report.'in p.name:
            stage=int(p.name[5:7]);oldfile=(U19/'neon/corrections'/p.name) if stage==18 else U19/'neon'/p.name[8:]
            lines=oldfile.read_text().splitlines()
            diff=fix(f'stage{stage}_report_line_diffs')
            for row in diff[diff.doc==p.name].itertuples():
                if lines[row.line_no-1]!=row.before:mismatches.append(row.line_no)
                lines[row.line_no-1]=row.after;changes+=1
            lines='\n'.join(lines).splitlines()
            # Adjust links just as in the regenerated versions, separate other edits.
            clean=lambda txt:re.sub(r'\]\([^)]+\)',']()',txt)
            body_diffs=[k+1 for k,(a,b)in enumerate(zip(lines,content))if clean(a)!=clean(b)]
            print(p.name,len(content),len(lines),'other differences',body_diffs[:25])
        else:body_diffs=[]
        rows.append(dict(doc=p.name,links=len(links),broken=' '.join(missing),reported=len(listed),changes=changes,wrong_before=str(mismatches),body_mismatch=str(body_diffs)))
    x=save('A_text',rows);print(x.to_string(index=False))
    hs=[];pref=fix('preflight_timeline_7versions')
    for a in pref.itertuples():
        def get(fn):return sp.check_output(['git','-C',str(R),'show',a.commit+':round-05/stage-19/neon/'+fn])
        wrapper=sha(get('src/run_s19_b.py'));seal=sha(get('seal_B_prereg.txt'))
        hs.append(dict(rev=a.commit,wrapper=wrapper,seal=seal,claimed=a.run_s19_b_sha256,match_script=wrapper==a.run_s19_b_sha256,match_seal=seal==a.run_s19_b_sha256))
    print(save('A_history',hs)[['match_script','match_seal']].sum().to_dict())
jobs=[];fin=[];ratios=[];events=[]
if __name__=='__main__':check();reports()
