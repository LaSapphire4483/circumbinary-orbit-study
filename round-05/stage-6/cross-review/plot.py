from bridge import H
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt, matplotlib.font_manager as fm
from matplotlib.ticker import FuncFormatter
font='/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc'
if Path(font).exists():
    fm.fontManager.addfont(font)
    plt.rcParams['font.family']=fm.FontProperties(fname=font).get_name()
ink='#17314b'; muted='#496378'; blue='#21549a'; teal='#007968'; red='#b34426'
d=pd.read_csv('delays.csv').sort_values(['seed','rtol'],ascending=[True,False])
for lang in ['zh','en']:
    def tr(a,b):return a if lang=='zh' else b
    fig=plt.figure(figsize=(11.2,5.65),facecolor='#fcfdfc')
    fig.text(.055,.90,tr('去除 11∶2 项后，四组都多维持了至少 1,766 年的锁定','All four pairs show delayed loss of the outer lock'),weight='bold',size=21,color=ink)
    fig.text(.055,.827,tr('交换后复算  /  两套第 19,061 年的状态 × 两档相对容差  /  模拟截止于第 23,245 年','Post-exchange test  /  Two states at year 19,061 × two tolerances  /  End of run at year 23,245'),size=11.8,color=muted)
    ax=fig.add_axes([.20,.21,.735,.53],facecolor='none')
    end=1500*H
    ax.set_xlim(20460,23465); ax.set_ylim(-.6,3.68)
    ax.set_xticks([20500,21000,21500,22000,22500,23000])
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x,p:f'{x:,.0f}'))
    ax.spines[:].set_visible(False);ax.set_yticks([]);ax.tick_params(length=0,labelsize=11,colors=muted)
    ax.grid(axis='x',color='#dce4e8',lw=.85)
    ax.axvline(end,color=muted,lw=1,ls=(0,(3,3)))
    for i,row in enumerate(d.itertuples()):
        y=3-i;right=end if row.censored else row.off
        name=tr('档案 A','State A') if row.seed=='coarse' else tr('档案 B','State B')
        ax.text(20370,y,name+'    '+('$10^{-12}$' if row.rtol==1e-12 else '$10^{-13}$'),ha='right',va='center',size=11.7,color=ink)
        ax.plot([row.base,right],[y,y],zorder=2,lw=2.3,color='#8cb6b5')
        ax.plot(row.base,y,'o',ms=9,color=blue,zorder=3)
        ax.text(row.base-42,y,f'{row.base:,.0f}',va='center',ha='right',size=11,color=blue)
        if row.censored:
            ax.scatter(end,y,marker='>',s=88,facecolor='#fcfdfc',edgecolor=teal,lw=1.7,zorder=4)
        else:
            ax.plot(right,y,'D',ms=7.5,color=red)
            ax.text(right,y+.20,f'{right:,.0f}',ha='center',color=red,size=11)
        label=(f'> {int(row.limit):,}' if row.censored else f'{row.limit:,.0f}')+tr(' 年',' yr')
        ax.text((row.base+right)/2,y+.04,label,ha='center',va='bottom',color=teal,size=12,weight='bold')
    fig.text(.95,.203,tr('年','yr'),color=muted,size=10)
    for x,color,label,marker in [(.065,blue,tr('原始引力下失锁','Full gravity, lock lost'),'o'),(.345,red,tr('去项后仍失锁','Removed, lock lost'),'D'),(.625,teal,tr('到截止时仍锁定，标出延迟下限','Removed, still locked at cutoff'),'>')]:
        fig.add_artist(plt.Line2D([x],[.079],transform=fig.transFigure,marker=marker,color=color,mfc='white' if marker=='>' else color,mew=1.5,markersize=8))
        fig.text(x+.018,.079,label,va='center',size=11,color=color)
    fig.savefig(f'delay.{lang}.png',dpi=160)
    plt.close(fig)
