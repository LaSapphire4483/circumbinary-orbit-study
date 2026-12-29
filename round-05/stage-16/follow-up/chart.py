"""Plot archived Stage 16 separations only. No trajectory propagation."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm, ticker as tk
from matplotlib.lines import Line2D
def draw(lang):
    zh=lang=='zh'
    def l(c,e):return c if zh else e
    font=Path('/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc')
    if zh and font.exists():
        fm.fontManager.addfont(str(font))
        plt.rcParams['font.family']=fm.FontProperties(fname=str(font)).get_name()
    else:plt.rcParams['font.family']='DejaVu Sans' if not zh else 'Noto Sans CJK SC'
    ink='#122F46';muted='#425D70';c='#006D84';n='#BD4925';paper='#fffefa';grid='#dbe3e4'
    plt.rcParams.update({'text.color':ink,'axes.labelcolor':muted,'xtick.color':muted,
                         'ytick.color':muted,'font.size':11,'axes.spines.top':False,
                         'axes.spines.left':False,'axes.spines.right':False,'axes.spines.bottom':False,
                         'axes.formatter.useoffset':False,'xtick.major.size':0,'ytick.major.size':0,
                         'axes.facecolor':paper,'figure.facecolor':paper})
    dat=pd.read_csv('paired_edges.csv').query('arm=="Y" and steps==128000 and 1680<=edge<=1800')
    win=pd.read_csv('ratios.csv')
    fig=plt.figure(figsize=(12,6.5))
    def label(x,y,text,size=10,color=ink,weight='normal',**kwargs):
        fig.text(x,y,text,fontsize=size,color=color,fontweight=weight,**kwargs)
    label(.064,.934,l('双星轨道研究     /     第五轮 · 第十六阶段旧档复查     /     Y 组','CIRCUMBINARY ORBITS     /     ROUND 5    ·    STAGE 16 REANALYSIS     /     Y'),10,c,'bold')
    label(.064,.854,l('两套程序从相同起点出发，算出的轨道相差多远？','How far apart do the two solvers drift from each starting state?'),19,ink,'bold')
    label(.064,.798,l('C128 和 N96 是两个历史起点。对每个起点，分别比较 Codex 和 Neon 算出的位置和动量。','C128 and N96 label two seeds. For each one, compare the position and momentum from Codex and Neon.'),11,muted)
    a=fig.add_axes([.09,.245,.497,.405]); b=fig.add_axes([.675,.245,.276,.405])
    label(.064,.711,l('段界的状态间距','Distance at each boundary'),13,ink,'bold')
    label(.644,.711,l('每 20 段的均方根间距之比','Ratio of 20-segment RMS distances'),12.3,ink,'bold')
    label(.644,.666,l('C128 ÷ N96   ·   每段 256 点','C128 ÷ N96   ·   256 samples per segment'),9.6,muted)
    label(.064,.666,l('每段 128,000 步   ·   无量纲，对数刻度','128,000 steps per segment   ·   dimensionless, log scale'),9.5,muted)
    for axis in (a,b):
        axis.set_axisbelow(True);axis.grid(axis='y',color=grid,lw=.8);axis.tick_params(pad=6,labelsize=10)
    a.set_yscale('log');a.set_ylim(2e-9,2e-2);a.set_xlim(1678,1802)
    a.set_yticks([10.**k for k in range(-8,-1)]);a.yaxis.set_minor_locator(tk.NullLocator())
    a.set_xticks(np.arange(1680,1801,20));a.axvspan(1720,1740,color='#F8E1A3',alpha=.62,zorder=0)
    a.text(1730,5.7e-3,l('试验窗','Test'),ha='center',va='center',color='#765319',size=10)
    for seed,col,ls in [('C128',c,'-'),('N96',n,'--')]:
        ss=dat[dat.seed==seed];a.plot(ss.edge,ss.d,color=col,ls=ls,lw=2,label=seed)
        tt=ss[ss.edge.isin([1720,1740])];a.scatter(tt.edge,tt.d,color=col,edgecolor=paper,lw=.8,s=45,zorder=6)
    a.legend(ncol=2,loc='upper left',frameon=False,fontsize=10,columnspacing=1,handlelength=1.5,borderaxespad=.4)
    a.set_xlabel(l('段界编号','Segment boundary'),fontsize=10,labelpad=7)
    b.set_ylim(0,19.5);b.set_yticks([0,4,8,12,16]);b.set_xticks([0,1],['1700–1720','1720–1740'])
    b.axhline(1,ls=(0,(2,3)),c='#647683',lw=.85,zorder=1)
    for num,dx,col in [(96000,-.185,'#36566F'),(128000,.185,'#799DB4')]:
        xx=np.array([0,1])+dx;yy=win[(win.n==num)&win.start.isin([1700,1720])].sort_values('start').rms256
        b.bar(xx,yy,width=.323,color=col,zorder=2)
        for x,y in zip(xx,yy):
            b.text(x,y+.55,f'{y:.2f}',ha='center',fontsize=10,color=ink,weight='bold')
    b.set_xlim(-.56,1.56)
    b.legend(handles=[Line2D([0],[0],color=color,linewidth=7,label=lab)for color,lab in [('#36566F',l('96,000 步','96k steps')),('#799DB4',l('128,000 步','128k steps'))]],ncol=2,frameon=False,fontsize=9,handlelength=1.15,columnspacing=1.7,loc='upper center',bbox_to_anchor=(.5,-.08))
    fig.add_artist(Line2D([.064,.95],[.129,.129],color=grid,lw=1))
    label(.064,.078,l('每个窗口约 310 年。比值接近 1 表示两个起点的程序间距相近。比值变大也可能因为 N96 的间距缩小。','Each window spans about 310 years. A ratio near 1 means similar gaps. The ratio can also rise if the N96 gap shrinks.'),10,ink)
    label(.064,.032,l('这些间距只衡量两套程序的分歧。它们不能给出轨道真值、失锁时刻或混沌证据。','These gaps measure numerical disagreement. They cannot identify the true orbit, a loss of lock or chaos on their own.'),9.6,muted)
    fig.savefig(f'separation.{lang}.png',dpi=180)
    fig.savefig(f'/tmp/plan17-{lang}.png',dpi=85)
    plt.close(fig)
for lang in ('zh','en'):draw(lang)
