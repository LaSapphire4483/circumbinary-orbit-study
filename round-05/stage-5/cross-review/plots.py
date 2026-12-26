"""Quantitative displays for R05/S5, generated from the tables."""
import os
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt,font_manager
from matplotlib.ticker import FuncFormatter,NullLocator
import numpy as np,pandas as pd
os.chdir(Path(__file__).resolve().parent)
font='/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc'
if Path(font).is_file():
    font_manager.fontManager.addfont(font)
    name=font_manager.FontProperties(fname=font).get_name()
else:name='sans-serif'
navy='#132e45';blue='#22619a';green='#087763';gold='#b75b11';grey='#516279';pink='#ab304b'
plt.rcParams.update({'font.family':name,'text.color':navy,'axes.labelcolor':navy,
   'font.size':12,'axes.spines.top':False,'axes.spines.right':False,
   'axes.spines.left':False,'axes.spines.bottom':False,'axes.unicode_minus':False,
   'xtick.color':grey,'ytick.color':grey,'xtick.major.size':0,'ytick.major.size':0})
dense=pd.read_csv('dense.csv')
q=dense.query("solver=='ias15' and sign==-1 and n==64000 and t>20795")
v=pd.read_csv('dop853.csv').query("solver=='ias15'")
p=pd.read_csv('profiles.csv').query("solver=='ias15' and sign==-1 and kicks and 20795<t<21121")
cut=q.cut.iloc[0]
rates=pd.read_csv('growth.csv')
for lang in ['zh','en']:
    def tr(a,b):return a if lang=='zh' else b
    def label(fig,a,b):
        fig.text(.06,.947,a,va='top',fontsize=18,weight='bold')
        fig.text(.06,.864,b,va='top',fontsize=11.5,color=grey)
    fig=plt.figure(figsize=(11,6.35),facecolor='white')
    label(fig,tr('原检查点之后，轨道轮廓在失锁前分开了','Orbital profiles separate before the loss of lock'),
        tr('7 号初相  /  IAS15 负扰动  /  每点代表从该年开始的 20 年观测窗','Phase 7   /   IAS15 negative offset   /   Each point starts a 20-year measurement'))
    ax=fig.add_axes([.095,.22,.85,.53])
    ax.set_yscale('log');ax.set_ylim(.07,50);ax.set_xlim(20785,21140)
    ax.set_yticks([.1,.3,1,3,10,30],['0.1%','0.3%','1%','3%','10%','30%'])
    ax.yaxis.set_minor_locator(NullLocator())
    ax.set_xticks([20800,20850,20900,20950,21000,21050,21100])
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x:,.0f}'))
    ax.grid(axis='y',color='#e1e8ec');ax.set_axisbelow(True)
    ax.axvspan(21029.22,21091.21,color='#ddf4ee',alpha=.8)
    ax.axhline(1,color=gold,ls='--',lw=1.5)
    ax.axvline(cut,color=pink,ls='--',lw=1.5)
    ax.plot(q.t,q.G_pct,color=blue,lw=2,marker='o',ms=5,zorder=3)
    ax.scatter(v.t,v.dop_pct,s=92,edgecolor=green,facecolors='none',linewidths=1.2,zorder=4)
    ax.scatter(p.t,p.G_pct,marker='D',s=68,color=gold,zorder=5,edgecolor='white',lw=1)
    ax.text(.00,1.06,tr('共转系同方位半径差 / 参考半径','Co-rotating radial profile difference / reference radius'),transform=ax.transAxes,fontsize=11)
    ax.text(.952,1.06,tr('第 21,122 年失锁','Unlock at year 21,122'),transform=ax.transAxes,ha='right',color=pink,fontsize=11)
    ax.text(20804,1.65,tr('20,828 年 · 1.18%','20,828  ·  1.18%'),fontsize=11)
    ax.text(20880,1.12,tr('1% 判据','1% threshold'),color=gold,fontsize=10.5)
    ax.annotate(tr('Neon 原检查点\n20,998 年 · 0.54%','Neon checkpoint\n20,998  ·  0.54%'),
        xy=(p.t.iloc[0],p.G_pct.iloc[0]),xytext=(20997,.10),ha='center',color=gold,fontsize=10.5,
        arrowprops=dict(arrowstyle='-',color=gold,shrinkB=7,lw=1.1))
    ax.text(21073,21.618,tr('21,091 年 · 21.62%','21,091  ·  21.62%'),ha='right',va='center',fontsize=11,color=green)
    ax.text(21060,.13,tr('连续五窗\n超过 1%','Five windows\nabove 1%'),ha='center',fontsize=10,color=green)
    ax.tick_params(pad=8)
    fig.text(.06,.10,tr('蓝点为独立短窗回放，绿圈为 DOP853 抽查。最后一窗结束于第 21,111 年，距失锁约 11 年。','Blue dots show short replays. Green rings mark DOP853 checks. The last window ends 11 years before unlock.'),fontsize=11)
    fig.text(.06,.05,tr('相邻窗口起点相隔约 15.5 年，有重叠。虚线标出判据与较早的失锁时刻。','Adjacent windows start 15.5 years apart and overlap. Dashed lines mark the threshold and earlier unlock.'),fontsize=10.4,color=grey)
    fig.savefig('last-windows.'+lang+'.png',dpi=154)
    plt.close(fig)
    fig=plt.figure(figsize=(10.8,6.2),facecolor='white')
    label(fig,tr('双星收缩时，7 号的微扰增长明显加快','Perturbations grow faster during binary contraction'),
        tr('相同标称初态和 x 方向  /  平均对数增长率（每千年） /  横轴为对数刻度','Phase 7   /   Matched initial state and x direction   /   Mean log growth per 1,000 yr, log axis'))
    labels=[tr('开普勒解析解','Analytic Kepler'),tr('静态四体 · Neon','Static · Neon'),tr('静态四体 · Codex','Static · Codex'),
            'WHFast dt','WHFast dt/2','IAS15 (1e-9)','IAS15 (1e-11)',tr('Codex 粗步长','Codex coarse'),tr('Codex 细步长','Codex fine')]
    tags=['Kepler','static_ias15_dx0','static','whfast_dt_dx0','whfast_dt2_dx0','ias15_eps9_dx0','ias15_eps11_dx0','coarse','fine']
    a=rates.set_index('case').loc[tags]
    for j,w in enumerate(['precursor','late']):
        ax=fig.add_axes([.235+.395*j,.2,.333,.52]); y=np.arange(len(a));x=a[w].values*1000
        ax.set_xscale('log');ax.set_xlim(.018,31);ax.set_ylim(8.5,-.5)
        ax.axvspan(.018,max(x[:3]),color='#edf1f6')
        ax.set_title(['12,088 – 18,968 '+tr('年','yr'),'19,061 – 23,245 '+tr('年','yr')][j],fontsize=12.5,pad=11)
        ax.set_xticks([.03,.1,.3,1,3,10],['0.03','0.1','0.3','1','3','10'])
        ax.xaxis.set_minor_locator(NullLocator());ax.set_yticks(y,labels if not j else ['']*len(y))
        ax.grid(axis='x',color='#e1e8ec');ax.set_axisbelow(True)
        ax.axhline(2.5,color='#cfd6df');ax.tick_params(labelsize=10.8,pad=6)
        for i,value in enumerate(x):
            color=grey if i<3 else blue if i<7 else green
            ax.scatter([value],[i],s=43,c=color)
            ax.annotate(f'{value:.3f}' if value<1 else f'{value:.2f}',(value,i),xytext=(8,0),textcoords='offset points',va='center',fontsize=10,color=color)
    fig.text(.06,.083,tr('灰色为两类对照。蓝点为 Neon 的四种配置，绿点为 Codex 的两种步长。','Gray marks controls, blue the four Neon configurations, and green the two Codex step sizes.'),fontsize=11)
    fig.text(.06,.038,tr('此处固定初始偏移为零。Neon 另外 10 条改变初态的轨迹见数值表。','Initial offset is fixed at zero here. The tables include ten other Neon runs with shifted starts.'),fontsize=10.5,color=grey)
    fig.savefig('growth.'+lang+'.png',dpi=150);plt.close(fig)
