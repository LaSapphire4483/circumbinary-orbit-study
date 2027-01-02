"""Check actual bilingual files, timings, paths and tolerances separately from the original scripts."""
from raw import *
import re,difflib,json,subprocess as sp
from decimal import Decimal
R20=T/'cross-review';U=N/'corrections'
old=read(R20/'report_audit.csv')
tab=read(U/'report_audit_s20_corrected.csv')
# Reuse the public Stage 20 table parser with an explicit data directory and the NEW report paths.
source=(R20/'textaudit.py').read_text()
source=source.replace('from common import *','').replace("N/f'report.{lang}.md'","U/f'stage20.report.{lang}.md'").replace("save('report_audit'","save('A_tables'")
def sz(tag):return read(T/'neon/data'/f'{tag}.csv')
exec(compile(source,'stage20-cross-review-textaudit','exec'))
a=read('A_tables.csv')
assert len(a)==len(tab)==len(old)==472 and a.rounded.all()
for q,w in [(a,tab),(old,tab)]:
    for k in ('lang','metric','key','raw'):assert np.array_equal(q[k],w[k]),k
assert np.array_equal(a.line,tab.fixed_line)and np.array_equal(a.printed,tab.printed_new)
print('Corrected rows',a.loc[a.printed!=old.printed].groupby(['lang','metric']).size().to_dict())
expected=[];links=[];prose=[]
for lang in ('zh','en'):
    b=(T/f'neon/report.{lang}.md').read_text().splitlines()
    f=U/f'stage20.report.{lang}.md';c=f.read_text().splitlines()
    for op,i,j,k,l in difflib.SequenceMatcher(None,b,c).get_opcodes():
        if op!='equal':expected.append(dict(lang=lang,op=op,orig_lines=f'{i+1}-{j}',fixed_lines=f'{k+1}-{l}',orig_text=' \\n '.join(b[i:j]),fixed_text=' \\n '.join(c[k:l])))
    for j in [2,3]:
        hist=read(R20/'B2_geometry.csv')
        rr=hist[(hist.team=='N')&(hist.center==j)&(hist.n==128000)&(hist.window=='1740')].set_index('model')
        actual=[float(x)for x in re.search('N96 · '+('C'if j==2 else 'N')+'\x60: \x60([0-9. →]+)',c[22]).group(1).split(' → ')]
        for x,y in zip(actual,['L0','L05','L1']):
            value=rr.loc[y].A
            prose.append(dict(lang=lang,line=23,center=j,model=y,printed=x,true=value,correct=round(value,3),match=round(value,3)==x))
    for pth in [f,U/f'stage20_errata.{lang}.md',N/f'verdict_A.{lang}.md',N/f'report.{lang}.md',N/f'preregistration_A.{lang}.md',N/f'preregistration_B.{lang}.md']:
        for ix,line in enumerate(pth.read_text().splitlines(),1):
            for target in re.findall(r'\]\(([^)]+)\)',line):
                end=target.split('#')[0]
                if '://'in end:continue
                dest=(pth.parent/end).resolve()
                k=dest.relative_to(N.parents[2])
                if not dest.is_relative_to(N):dest=R/k
                links.append(dict(source=str(pth.relative_to(N)),line=ix,target=target,exists=dest.exists()))
assert expected==list(csv.DictReader((U/'stage20_report_line_diffs.csv').open()))
df=save('A_links',links);print('local links',len(df),sum(df.source.str.startswith('corrections/')),sum(~df.exists))
save('A_prose',prose)
snap=read(R20/'A_history.csv')
a=read(U/'preflight_timeline_7versions_fixed.csv')
assert len(a)==7
for x in a.itertuples():
    for pa,reported,target in [('src/run_s19_b.py',x.run_s19_b_py_sha256,'wrapper'),('seal_B_prereg.txt',x.seal_B_prereg_txt_sha256,'seal')]:
        assert sha(sp.check_output(['git','-C',str(R),'show',x.commit+':round-05/stage-19/neon/'+pa]))==reported==snap[snap.rev==x.commit].iloc[0][target]
pref=json.loads((U/'b_preflight_checks_fixed.json').read_text())
pil=pref['pilot_1seg_checks']
assert [x['center']for x in pil if x['scal_closure_1seg']>=1e-10]==[1] and all(x['scal_closure_1seg']<1e-9 for x in pil)
assert pref['all_original_preflight_passed']==False and pref['all_amended_preflight_passed'] and 'all_preregistered_preflight_passed'not in pref
print('7 pairs of SHA, pilot 3+4 checks passed')
for x in read(N/'data/a3_alpha_parsing_audit.csv').itertuples():
    assert x.s21_starts_alpha_hex==x.alpha_roundtrip_hex==starts[f'j{x.center}_ref'].alpha_hex==float(centres.alpha.iloc[x.center]).hex()
print('alpha joins exactly')
r=read('posthoc_native.csv');assert len(r)==18 and (r.changed==0).all()
for x in read(N/'data/a2_native_twopath_replay.csv').itertuples():
    assert x.archived_npz_sha256==r.loc[(r.id==f'j{x.center}_ref')&(r.n==x.n)&(r['mode']=='A'),'hash'].iloc[0] and x.edges_80_diff_bits==x.dense_48_diff_bits==0
print('all four native hashes matched')
