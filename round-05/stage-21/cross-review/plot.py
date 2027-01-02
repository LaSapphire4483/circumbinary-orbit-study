from pathlib import Path
import pandas as pd,numpy as np
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
mpl.rcParams.update({'font.family':['DejaVu Sans','Noto Sans CJK JP'],'axes.unicode_minus':False,'font.size':10.5,'axes.spines.top':False,'axes.spines.right':False})
raw=pd.read_csv('B_pairs.csv')
w=pd.read_csv('posthoc_weights.csv')
col=['#12695d','#b54516','#365888','#7e4273']
figbg='#fffcf6'
for lang in ('zh','en'):
    def L(x,y):return x if lang=='zh'else y
    f,axes=plt.subplots(1,2,figsize=(11.25,5.5),facecolor=figbg)
    f.subplots_adjust(top=.73,left=.08,right=.98,bottom=.24,wspace=.24)
    f.text(.06,.90,L('同一条轨道，微扰方向可以改变抵消的强弱','The perturbation direction can reverse the effect on cancellation'),color='#17354c',fontsize=16,weight='bold')
    f.text(.06,.83,L('后五段 · N 来源 · 每段 128,000 步 · 线为 Codex，空心点为 Neon','Final five segments · N starts · 128,000 steps per segment · Codex lines and Neon open markers'),color='#456377',fontsize=11)
    for ax in axes:
        ax.set_facecolor(figbg);ax.set_ylim(0,15.5);ax.set_xlim(-3,103);ax.axhline(2,ls=':',color='#637885');ax.grid(axis='y',color='#d9dfe1',lw=.6);ax.set_axisbelow(True)
        ax.set_xlabel(L('移除指定 10∶2 项的比例 (%)','Fraction of selected 10∶2 component removed (%)'))
        ax.set_xticks([0,25,50,75,100]);ax.set_yticks([0,2,5,10,15])
    a,b=axes;a.set_ylabel(L('两股响应的残余 ρ (%)','Residual ρ (%)'))
    a.set_title(L('原相位 · 七档强度','Reference phase · seven strengths'),loc='left')
    b.set_title(L('N96 · 平近点角偏移 −0.01°','N96 · mean anomaly shift −0.01°'),loc='left')
    for idx,label in enumerate(['C128','N96']):
        s=raw[(raw.id=='j%d_ref'%(1+idx*2))&(raw.frame=='carry')&(raw.window=='late')&raw.arm.str.startswith('r')].sort_values('arm')
        x=s.arm.str[1:].astype(float)*100/32
        a.plot(x,100*s.C_rho,color=col[idx],lw=2,label=label);a.plot(x,100*s.N_rho,'o',mfc=figbg,mec=col[idx],mew=1.7)
    for j,(mode,label) in enumerate([('primary',L('随轨道搬运','Transported')),('fixed',L('固定原方向','Fixed direction')),('weight',L('只改法向权重','Weight only'))]):
        p=w.query("id=='j3_mS-' and n==128000 and window=='late' and mode==@mode")
        y=lambda t:100*p[p.team==t].sort_values('arm').rho
        b.plot([0,50,100],y('C'),color=col[j],ls='--'if j==2 else '-',lw=2,label=label);b.plot([0,50,100],y('N'),['o','s','^'][j],mfc=figbg,mec=col[j],mew=1.7,ms=6)
    for ax in axes:ax.legend(loc='upper left',bbox_to_anchor=(0,-.21),ncol=3,fontsize=9,frameon=False,handlelength=1.5,columnspacing=1.1)
    f.text(.06,.028,L('虚点线为 2% 门槛。“只改法向权重”使用双方封存后的矩阵重建。','Dotted line at 2%. Weight-only curves are reconstructions made after both seals.'),fontsize=9,color='#456377')
    f.savefig(f'comparison.{lang}.png',dpi=138);plt.close(f)
