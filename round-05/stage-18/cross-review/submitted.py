"""Reconcile submitted tables to recomputed quantities. Keep differences instead of rounding them away."""
from compare import *
logs=[]
def cross(label,a,b,keys,columns):
    assert set(map(tuple,a[keys].values))==set(map(tuple,b[keys].values)),label
    a=a.set_index(keys).sort_index();b=b.set_index(keys).sort_index();assert a.index.is_unique and b.index.equals(a.index),label
    for col in columns.split():
        col1,col2=col.split('/') if '/'in col else (col,col)
        v=a[col1].to_numpy(float);w=b[col2].to_numpy(float)
        assert np.array_equal(np.isfinite(v),np.isfinite(w)),[label,col]
        d=abs(v-w);j=np.nanargmax(d)
        logs.append(dict(table=label,recomputed=col1,submitted=col2,rows=len(v),finite=np.isfinite(v).sum(),max_abs=d[j],where=str(a.index[j]),measured=v[j],archived=w[j]))
def main():
    R=tab('response');U=tab('superposition');A=tab('a_comparison');M=tab('matrix_check');O=tab('orbital');G=tab('gates');Z=tab('ratios')
    for team in 'CN':
        a=R[R.team==team];w=a[a.t==0];d=a[a.t==1740];edges=a[a.t>0]
        s=U[U.team==team];m=M[M.team==team];p=O[O.team==team]
        g=G[G.team==team];z=Z[Z.team==team];ac=A[A.team==team];ka=key[:-1]
        if team=='C':
            cross('A1 Codex via Neon',ac,ntable('a1_codex_diag_rescore'),ka,'G/gain_G E/rel_E mid/mid_ratio E_old/ref_axis_rel actual_gain signal eligible/all_gates_pass')
            cross('C gains',a,ctable('gains'),idx,'G h Gr/Gpos Gp/Gmom mid signal eligible')
            cross('C vector',edges,ctable('response_vectors'),idx,'Rx/R_x Ry/R_y Rpx/R_px Rpy/R_py')
            cross('C direct',a.query('direction=="direct"'),ctable('direct'),idx,'G actual_gain/actual E/res')
            cross('C matrix',m,ctable('response_vectors').query('t==1740'),key,'oldG_realized/prior_matrix_gain err_realized/prior_matrix_error')
            cross('C prior E',ac,ctable('direct').query('t==1740'),key,'E_old/prior_vector_error')
            cross('C orbital',p,ctable('observables').replace({'t':{'rms':'0'}}).astype({'t':int}),idx,'da dex dey devec longitude canonical velocity')
            cross('C linear',s,ctable('reconstruction'),idx,'T/termT N/termN angle/angle_deg predicted gain/observed error cancel/cancel_ratio reduction/cancel_fraction')
        else:
            ca=ntable('a2_neon_direct_1740')
            cross('A2 Neon',ac,ca,ka,'G/gain_G_neon E/E_rel_neon actual_gain/actual_gain_neon mid/mid_ratio_neon signal/signal_neon E_old/s17_neon_4axis_E eligible/all_gates_pass')
            cross('A2 Neon window',w.query('direction=="direct"'),ca,ka,'G/G_rms_256_neon E/E_rms_256_neon')
            cross('A2 Neon paired',tab('matched').query('direction=="direct" and t==1740'),ca,ka,'G_rel/rel_diff_G_vs_codex')
            cross('N edges',edges,ntable('b_pairs_edges').rename(columns={'edge':'t'}),idx,'G Gr/G_r Gp/G_p mid/mid_ratio signal')
            bn=ntable('b_pairs_1740')
            cross('N endpoint',d,bn,key,'h/h_actual Rx Ry Rpx Rpy G/G_1740 Gr/G_r_1740 Gp/G_p_1740 mid/mid_1740 signal/signal_1740 E/E_actual_direct')
            cross('N window',w,bn,key,'G/G_rms_256 Gr/Gr_rms_256 Gp/Gp_rms_256')
            cross('N endpoint orbital',p.query('t==1740'),bn,key,'dr/dr_1740_au dp/dp_1740_auyr da/da_1740_au devec/de_vec_1740 longitude/dlam_short_1740_deg canonical/dth_can_1740_deg velocity/dth_phys_1740_deg')
            cross('N linear',s.query('t==1740'),ntable('b_q1_superposition').rename(columns={'target_dir':'direction'}),key,'b/b_coeff T/norm_tan_term N/norm_norm_term angle/angle_tan_norm_deg predicted/G_pred gain/G_obs error/rel_vec_residual cancel/cancellation_factor accepted/accept_linear_0p20 resolved/all_inputs_pass_gates')
            cross('N matrix',m,bn,key,'oldG/s17_M_pred_G err_planned/s17_M_rel_vec_err')
            cross('N eligibility',g.query('t==1740'),ntable('b_quality_gates'),['center','direction'],'size_factor/spread_size_1740 step_factor/spread_grid_1740 all_factor/spread_4cell_1740 mid_max/max_mid_1740 signal_min/min_signal_1740 eligible/all_gates_pass')
            for t,field in [(0,'ratio_rms256'),(1740,'ratio_1740')]:
                sub=z[z.t==t]
                cross('N history '+str(t),sub[sub.scope=='C128/N96'],ntable('b_q2_c128_over_n96').rename(columns=dict(direction='metric')),['source','n','power','metric'],'ratio/'+field)
                cross('N within '+str(t),sub.query('scope!="C128/N96" and metric!="flat_over_direct"'),ntable('b_within_center_ratios').rename(columns=dict(seed='scope',ratio_name='metric')),['scope','source','n','power','metric'],'ratio/'+field)
if __name__=='__main__':
    try:main()
    finally:
        t=write('reconciled',logs)
        if len(t):print(t[t.max_abs>1e-9].drop(columns='where').to_string(index=False))
