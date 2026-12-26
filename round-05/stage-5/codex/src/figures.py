"""Bilingual figures from archived annual rates and optional phase comparisons."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
r=Path('results')
a=pd.read_csv(r/'analytic_reset.csv').dropna()
b=pd.read_csv(r/'offsets.csv').query('case=="fine"').dropna()
j=pd.read_csv(r/'joined.csv').set_index('case')
k=pd.read_csv(r/'rates.csv').set_index('case')
dark='#18324C';turq='#08796F';rust='#BB571C';grey='#4F647B'
for lang in ['zh','en']:
    def tr(c,e):return c if lang=='zh' else e
    plt.rcParams.update({'font.family':tr('Noto Sans CJK JP','DejaVu Sans'),'font.size':10,'text.color':dark,'axes.unicode_minus':False})
    fig,ax=plt.subplots(1,2,figsize=(11.5,5.4),sharex=True,sharey=True)
    fig.subplots_adjust(left=.10,right=.96,top=.72,bottom=.23,wspace=.13)
    fig.text(.055,.89,tr('同一参考轨迹，三种扰动测量','Three ways to track one perturbation'),fontsize=19,weight='bold')
    fig.text(.055,.809,tr('全程平均增长率除以切向量结果。水平线为 1，越接近 1 越吻合。','Full-run rate divided by tangent rate. The horizontal reference at 1 indicates agreement.'),fontsize=11,color=grey)
    for axis,df,stable,name in zip(ax,[a,b],['stable_offset','offset'],[tr('开普勒对照','Kepler control'),tr('7 号四体系统 · 细步长','Phase 7, fine step')]):
        axis.set_title(name,fontsize=12,pad=12,weight='bold',color=dark)
        axis.set_yscale('log');axis.set_ylim(.6,220);axis.set_xlim(-.43,3.43)
        axis.set_xticks(range(4),[r'$10^{-10}$ / 6',r'$10^{-12}$ / 6',r'$10^{-10}$ / 32',r'$10^{-12}$ / 32'])
        axis.set_yticks([1,3,10,30,100],['1','3','10','30','100'])
        axis.minorticks_off();axis.tick_params(length=0,pad=7,labelcolor=grey)
        axis.grid(axis='y',color='#DDE5EC')
        for s in axis.spines.values():s.set_visible(False)
        axis.axhline(1,color=dark,lw=1.2,ls='--')
        for ix,(_,row) in enumerate(df.iterrows()):
            u=row.ordinary/row.tangent;v=row[stable]/row.tangent
            axis.plot([ix,ix],[v,u],color='#ABBCC6',zorder=1)
            axis.scatter([ix],[v],s=62,c=turq,zorder=3,marker='D')
            axis.scatter([ix],[u],s=68,c=rust,zorder=3)
            axis.text(ix,u*1.17,f'{u:.1f}×',ha='center',fontsize=10,color=rust)
    fig.text(.10,.106,tr('横轴为无量纲幅度 / 重置间隔（段）','Amplitude / reset interval (segments)'),color=grey)
    fig.text(.49,.106,tr('●  绝对坐标相减','●  Subtract positions'),color=rust,weight='bold')
    fig.text(.75,.106,tr('◆  直接推进有限偏移','◆  Evolve offsets'),color=turq,weight='bold')
    fig.text(.10,.04,tr('每段约 15.5 年。偏移初始方向为行星 x 轴，长度与速度按目标半径和圆速度归一化。','Each segment spans 15.5 yr. Initial x displacement. Norm uses the target radius and circular speed.'),fontsize=9,color=grey)
    plt.savefig(r/f'offsets.{lang}.png',dpi=145);plt.close(fig)
    if not (r/'ext_rates.csv').exists(): continue
    tbl=pd.read_csv(r/'ext_rates.csv')
    fig,ax=plt.subplots(1,2,figsize=(11,5.1),sharey=True,sharex=True)
    fig.subplots_adjust(left=.20,right=.955,top=.69,bottom=.24,wspace=.16)
    fig.text(.05,.884,tr('相同时间窗内，三个初相的扰动增长','Perturbation growth at three starting phases'),fontsize=18,weight='bold')
    fig.text(.05,.795,tr('初始 x 切向量的平均对数增长率，单位为每千年。三个初相共用同一物理模型。','Mean log growth per 1,000 yr for an initial x tangent. All three phases use the same physical model.'),color=grey,fontsize=10.2)
    for axis,col,label in zip(ax,['precursor','late'],['12,088–18,968','19,061–23,245']):
        axis.set_title(label+tr(' 年',' yr'),pad=10,weight='bold',fontsize=12,color=dark)
        for s in axis.spines.values():s.set_visible(False)
        axis.set_xscale('log');axis.set_xlim(.02,40)
        axis.set_yticks([3,2,1,0],[tr('7 号','Phase 7'),tr('0 号','Phase 0'),tr('15 号','Phase 15'),tr('开普勒','Kepler')])
        axis.set_xticks([.03,.1,.3,1,3,10,30],['0.03','0.1','0.3','1','3','10','30'])
        axis.minorticks_off();axis.tick_params(length=0,pad=8,labelcolor=grey)
        axis.grid(axis='x',color='#DDE5EC');axis.set_ylim(-.48,3.48)
        for ix,phase in [(3,7),(2,0),(1,15)]:
            if phase==7: pts=[j.loc[tag,col] for tag in ['coarse','fine','whfast_dt']]
            else:pts=[tbl[(tbl.phase==phase)&(tbl['case']==tag)][col].iat[0] for tag in [f'p{phase}_32000',f'p{phase}_64000','Neon_S4_whfast']]
            for y,x,m,color in zip([.19,0,-.19],pts,['o','D','s'],[turq,dark,rust]):
                axis.scatter(x*1000,ix+y,marker=m,color=color,s=46,zorder=4)
        axis.scatter(k.loc['kepler',col]*1000,0,marker='o',color=turq,s=46)
    fig.text(.13,.092,tr('●  Codex 粗步长','●  Codex coarse'),color=turq,weight='bold')
    fig.text(.385,.092,tr('◆  Codex 细步长','◆  Codex fine'),color=dark,weight='bold')
    fig.text(.625,.092,tr('■  Neon 第四阶段 WHFast 原步长','■  Neon Stage 4 WHFast, original step'),color=rust,weight='bold')
    fig.savefig(r/f'phases.{lang}.png',dpi=145);plt.close(fig)
