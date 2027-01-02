"""Plots use only qualified paired outputs."""
from pathlib import Path
import matplotlib as mp
mp.use('Agg')
from matplotlib import pyplot as plt
import pandas as pd
import numpy as np
mp.rcParams.update({'font.family':['DejaVu Sans','Noto Sans CJK JP'],'font.size':10,'axes.unicode_minus':False,'axes.spines.top':False,'axes.spines.right':False})
p=pd.read_csv('contrast.csv');r=pd.read_csv('boundaries.csv');f=pd.read_csv('heldout.csv')
colors=['#0c665e','#a33e26','#435fa0','#825a92'];bg='#fffcf6'
for lang in ['zh','en']:
    def L(a,b):return a if lang=='zh'else b
    fig,axs=plt.subplots(2,2,figsize=(12,8.7),facecolor=bg)
    fig.subplots_adjust(top=.82,hspace=.54,wspace=.28,left=.09,right=.97,bottom=.14)
    fig.text(.06,.925,L('初始方向与权重怎样影响两股响应的抵消','How initial weights and directions affect cancellation'),fontsize=17,color='#163d52',weight='bold')
    fig.text(.06,.87,L('后五段  ·  正值表示移除指定 10∶2 项后抵消变弱  ·  黑圈是零偏移预测','Final five segments  ·  Positive values mean weaker cancellation after removal  ·  Black rings show forecasts'),fontsize=10.5)
    for xx,j in enumerate([1,3]):
        ax=axs[0,xx];ax.set_title(('C128' if j==1 else 'N96')+' · N',loc='left')
        for k,(mode,lab)in enumerate(zip('TWJF',L(['搬运','只换权重','只换切向','固定'],['Transported','Weight','Tangent','Fixed']))):
            b=p[(p['mode']==mode)&(p.center==j)&(p.window=='late')].sort_values('i')
            y=np.where(b.sr!=0,b.drho*100,np.nan)
            ax.plot(b.i*2.5,y,color=colors[k],marker=['o','s','+','x'][k],lw=1.8,ls=['-','-','--','--'][k],label=lab,ms=5)
        z=f.query("metric=='drho' and window=='late' and center==@j")
        ax.scatter(z.i*2.5,100*z.pred,s=55,facecolors='none',edgecolors='#1b2931',lw=1.2,zorder=5)
        ax.axhline(0,color='#7e8b8c',lw=1)
        ax.set_ylabel(L('残余变化（百分点）','Residual change (pp)'))
        ax=axs[1,xx]
        for k,(m,lab)in enumerate([('rho',L('残余相等','Equal residual')),('gain',L('增益相等','Equal gain'))]):
            v=r[(r['mode']=='T')&(r.window=='late')&(r.center==j)&(r.metric==m)].sort_values('i')
            for n in ('s1','s2'):
                ax.scatter(v.i*2.5,np.where(v.resolved,v[n],np.nan),s=39,marker=['o','x'][k],color=colors[k],label=lab if n=='s1'else None)
        ax.plot(v.i*2.5,v.s_beta,color=colors[2],lw=1.5,label=L('实际权重比','Actual weight ratio'))
        ax.axhline(1,color='#7e8b8c',lw=1,ls=':')
        ax.set_ylabel(L('归一化权重比 s','Scaled weight s'))
        ax.set_ylim(.48,1.52)
        for ax in axs[:,xx]:
            ax.grid(axis='y',lw=.45,color='#ccd3d6');ax.set_axisbelow(True)
            ax.set_facecolor(bg);ax.set_xticks([-10,-5,0,5,10])
            ax.set_xlabel(L('平近点角偏移（千分之一度）','Mean anomaly shift (millidegrees)'))
    for row in [0,1]:
        axs[row,0].legend(loc='upper center',bbox_to_anchor=(1.14,-.235),ncol=4,frameon=False)
    fig.text(.055,.012,L('下图在搬运切向上求根。仅显示双档通过的内根。连线仅用于辨识离散采样。','Lower panels use the transported tangent. Only resolved interior roots are shown. Lines connect discrete tests.'),fontsize=9)
    fig.savefig('directions.'+lang+'.png',dpi=126)
    plt.close(fig)
