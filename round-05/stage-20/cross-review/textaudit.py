"""Compare the numerical entries in the main report tables with the matching machine-readable observables."""
from common import *
from decimal import Decimal
import re
audit=[];td=sz('b1_trough_formation');md=sz('b2_strength_midpoint');vd=sz('b2_twopath_verdicts')
def add(met,disp,real):
    dec=Decimal(disp.replace('−','-'))
    quantum=float(Decimal(1).scaleb(dec.as_tuple().exponent))
    diff=float(dec)-real
    audit.append(dict(lang=lang,line=idx,key=key,metric=met,printed=disp,raw=real,change=-diff,last_digits=abs(diff)/quantum,rounded=abs(diff)/quantum<.50001))
def col(i):
    return vals[i].strip().strip('*').strip('`').strip('%')
for lang in ['zh','en']:
    for idx,ln in enumerate((N/f'report.{lang}.md').read_text().splitlines(),1):
        if not ln.startswith('|'):continue
        vals=ln[1:-1].strip().split('|')
        if col(0) in ['1740','late'] and ' · 'in col(1):
            orig=col(0);seed0,source=col(1).split(' · ')
            w='1740'if orig=='1740' else 'late_1735_1740'
            key=orig+'_'+seed0+'_'+source
            if len(vals)==14:
                x=md[(md.n==128000)&(md.window==w)&(md.seed==seed0)&(md.source==source)].iloc[0]
                numbers=re.findall(r'[`]?([+−-]?[0-9]+[.][0-9]+)%?[`]?',' '.join(vals[2:13]))
                fields='q_0 q_05 q_1 mid_dev abs_mid_dev_over_abs_dq frac_progress_at_05 rho_0 rho_05 rho_1 G_0 G_05 G_1'.split()
                assert len(numbers)==len(fields)
                for field,val in zip(fields,numbers):add(field,val,x[field]*(100 if field in fields[4:6]else 1))
            elif len(vals)==11:
                x=vd[(vd.window==w)&(vd.seed==seed0)&(vd.source==source)].iloc[0]
                for z,field in enumerate('dq_net_128k r0_dq_E_128k r0_dq_P_128k r1_dq_E_128k r1_dq_P_128k max_vec_closure max_scal_closure max_grid_contrib_diff'.split(),2):add(field,col(z),x[field])
            else:print('unknown',lang,idx,len(vals))
        if col(0)in ['N96 · C','N96 · N'] and col(1)in ['96k','128k']:
            provider=col(0)[-1];n=int(col(1)[:-1])*1000
            rate=32000 if '32,000' in vals[2] else n
            key=f'N96_{provider}_{n}_{rate}'
            x=td[(td.n==n)&(td.provider==provider)&(td.steps_per_seg_grid==rate)].iloc[0]
            names='t_min G_min t_br_L t_br_R'.split()
            if provider=='N':names+=' t_near G_near t_peak G_peak peak_above_higher_min_pct'.split()
            names+=' lag_sample_lo_days lag_sample_hi_days lag_nbr_lo_days lag_nbr_hi_days'.split()
            vals0=re.findall(r'[+−-]?[0-9]+[.][0-9]+',' '.join(vals[3:9]))
            assert len(names)==len(vals0)
            for f,val in zip(names,vals0):add(f,val,x[f])
r=save('report_audit',audit)
print(r.groupby('lang').rounded.agg(['sum','size']))
print(r.query('lang=="zh" and not rounded').to_string(index=False))
