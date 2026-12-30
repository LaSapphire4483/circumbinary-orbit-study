"""Compare printed numbers with the sealed tables at the printed decimal precision."""
from compare import *
from decimal import Decimal
from re import match
def strip(x):return x.strip().strip('*').strip('`').rstrip('°×')
rows=[]
def score(label,field,printed,x):
    p=printed.rstrip('%')
    d=Decimal(p);value=float(d);quantum=float(Decimal(1).scaleb(d.as_tuple().exponent))
    true=x*100 if printed.endswith('%') else x
    error=abs(value-true)/quantum
    rows.append(dict(lang=lang,document=doc,line=i,selection=label,field=field,printed=printed,reference=true,rounding_units=error,consistent=error<=.5000001,material_print_gap=error>2))
a=ntable('a2_neon_direct_1740').set_index(['seed','source','n','power'])
b=ntable('b_pairs_1740').query("n==128000 and power==8 and source=='C'").set_index(['seed','direction'])
c=ntable('b_q1_superposition').query("n==128000 and power==8 and source=='C'").set_index(['seed','target_dir'])
d=ntable('b_q2_c128_over_n96').query('n==128000 and power==8').set_index(['source','direction'])
for lang,doc in product(['zh','en'],['report','verdict_A']):
    for i,line in enumerate((N18/(doc+'.'+lang+'.md')).read_text().splitlines(),1):
        if not line.startswith('|'):continue
        v=[strip(z) for z in line.strip('|').split('|')]
        if doc=='verdict_A' and v[0] in ['C128','N96']and len(v)==12:
            q=a.loc[v[0],v[1],int(v[2][:-1])*1000,int(v[3][-1])]
            for f,y in zip(['gain_G_neon','E_rel_neon','mid_ratio_neon','signal_neon','s17_neon_4axis_E','codex_diag_G','rel_diff_G_vs_codex'],v[4:9]+v[10:]):score('A2',f,y,q[f])
        if doc!='report':continue
        if len(v)==8 and match('c[0-3] ',v[0]):
            seed,src=v[0][3:].split('_');q=a.loc[seed,src,128000,int(v[1][-1])]
            for f,y in zip(['gain_G_neon','codex_diag_G','rel_diff_G_vs_codex','E_rel_neon','s17_neon_4axis_E','mid_ratio_neon'],v[2:]):score('3.1',f,y,q[f])
        elif len(v)==13 and v[0]in ['C128_C','N96_C']:
            q=b.loc[v[0][:-2],v[1]]
            for f,y in zip(['G_1740','G_r_1740','G_p_1740','G_rms_256','G_rms_edge_incl21','da_1740_au','dlam_short_1740_deg','de_vec_1740','dth_can_1740_deg','dth_phys_1740_deg','mid_1740'],v[2:]):score('5.1',f,y,q[f])
        elif len(v)==10 and v[0]in ['C128_C','N96_C']:
            q=c.loc[v[0][:-2],v[1]]
            for f,y in zip(['norm_tan_term','norm_norm_term','angle_tan_norm_deg','cancellation_factor','G_pred','G_obs','rel_vec_residual'],v[3:]):score('5.2 inferred',f,y,q[f])
        elif len(v)==6 and v[0]in labels:
            for j,src in enumerate('CN'):
                for f,y in zip(['ratio_1740','ratio_rms256'],v[1+2*j:3+2*j]):score('5.3',src+'_'+f,y,d.loc[(src,v[0]),f])
x=write('display_audit',rows)
print(x.groupby(['lang','selection']).agg(dict(line='size',consistent='sum',material_print_gap='sum')))
print(x.query("lang=='zh' and material_print_gap and selection!='5.2 inferred'").to_string(index=False))
print(x.query("lang=='zh' and selection=='5.1' and field=='mid_1740'")[['line','printed','reference','consistent']])
