import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
from matplotlib.lines import Line2D
from pathlib import Path
import pandas as pd,numpy as np
Path('figures').mkdir(exist_ok=True)
t=pd.read_csv('edges.csv')
d=pd.read_csv('separation.csv.gz')
font=Path('/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc')
sea='#006F67';blue='#305DA1';rust='#B14C1A';ink='#12344C';g='#496879'
mpl.rcParams.update({'font.family':fm.FontProperties(fname=font).get_name() if font.exists() else 'DejaVu Sans','font.size':11.5,'text.color':ink,'axes.labelcolor':g,'xtick.color':g,'ytick.color':g,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#cad8da','axes.axisbelow':True,'axes.titleweight':'bold'})
for lang in ['zh','en']:
    def say(a,b):return a if lang=='zh' else b
    fig,axes=plt.subplots(3,1,figsize=(11,9.5),sharex=True)
    fig.subplots_adjust(left=.107,right=.97,top=.83,bottom=.094,hspace=.31)
    fig.text(.068,.948,say('共用引力背景下的行星数值试验','Planet updates on a prescribed gravitational background'),fontsize=19,weight='bold')
    for ax in axes:
        ax.grid(color='#e0eaed',lw=.8);ax.set_xlim(1300,1500)
    for j,n in enumerate([96000,128000]):
        ax=axes[j]
        for a,c,ls,label in [('control',g,':',say('原引力','Control')),('P',blue,'-',say('普通加法','Plain')),('K',sea,'--',say('补偿加法','Compensated')),('W',rust,(0,(5,2,1,2)),say('扩展精度','Extended'))]:
            q=t[(t.arm==a)&(t.n==n)]
            ax.plot(q.edge,q.angle,label=label,color=c,lw=1.7,ls=ls)
        for v in [-180,180]:ax.axhline(v,color='#8e9da2',lw=.85,ls='--')
        ax.set_ylabel(say('外角偏离（°）','Offset (°)'))
        ax.set_title(say('每段 '+str(n)+' 步',f'{n:,} steps per segment'),loc='left',fontsize=13)
    h,l=axes[0].get_legend_handles_labels();fig.legend(h,l,loc='upper left',bbox_to_anchor=(.065,.928),ncol=4,frameon=False)
    ax=axes[2];ax.set_title(say('改变末次加法后，两条行星轨迹的外角差','Outer-angle differences with and without final-update compensation'),loc='left',fontsize=13)
    for n,c in [(96000,blue),(128000,rust)]:
        z=d[(d['first']=='P_'+str(n))&(d['second']=='K_'+str(n))]
        ax.semilogy(z.edge,np.maximum(1e-12,np.abs(z.delta_angle)),label=f'{n//1000}k',color=c,lw=1.45)
    ax.axhline(1,color=g,ls=':',lw=1)
    ax.set_ylabel(say('绝对差（°）','Absolute gap (°)'))
    ax.set_xlabel(say('全局段界','Global edge'))
    ax.legend(frameon=False,ncol=2,loc='lower right')
    fig.text(.105,.022,say('灰色虚线标出上下 180° 界限。底图为对数坐标，低于 1e-12 度的数值按下限绘制。','Dashed rules mark ±180°. The log plot uses a display floor of 1e-12 degrees.'),color=g,fontsize=10)
    fig.savefig(f'figures/compare.{lang}.png',dpi=155);plt.close(fig)
