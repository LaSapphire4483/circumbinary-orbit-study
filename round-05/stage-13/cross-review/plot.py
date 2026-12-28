from pathlib import Path
import os
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.ticker import FuncFormatter
import pandas as pd
os.chdir(Path(__file__).resolve().parent)
df=pd.read_csv('edges.csv.gz').pivot(index='edge',columns='id',values='angle')
ink='#17384a';muted='#466276';teal='#087462';blue='#22569c';orange='#b3441b';paper='#fffefa'
plt.rcParams.update({'font.family':FontProperties(fname='/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc').get_name(),'font.size':12,'text.color':ink,'axes.labelcolor':muted,'xtick.color':ink,'ytick.color':ink,'figure.facecolor':paper,'axes.facecolor':paper,'axes.spines.right':False,'axes.spines.top':False,'axes.spines.left':False,'axes.spines.bottom':False})
for lang in ('zh','en'):
 def s(a,b):return a if lang=='zh' else b
 fig,axes=plt.subplots(1,2,figsize=(12,6.1),sharey=True)
 fig.subplots_adjust(left=.078,right=.97,top=.70,bottom=.22,wspace=.11)
 fig.text(.054,.91,s('相同起点交给两套程序，晚越线的一方随步数改变','Same handoff, different solvers. The later crossing switches sides.'),fontsize=18,weight='bold')
 fig.text(.054,.842,s('每档均从 Codex 普通加法的第 1301 段状态出发。虚线为 −180°，圆圈标出首次越线。','Both codes start from the Codex plain state for that grid. Circles mark first exits past −180°.'),color=muted)
 for ax,n in zip(axes,[128000,96000]):
    ax.set_title(s(f'每段 {n:,} 步',f'{n:,} steps per segment'),loc='left',fontsize=14,weight='bold',pad=11)
    ax.grid(axis='y',color='#dee6e8');ax.set_axisbelow(True)
    ax.set(xlim=(1420.75,1427.3),xticks=range(1421,1428),ylim=(-420,0),yticks=[0,-90,-180,-270,-360])
    ax.tick_params(length=0,pad=6);ax.yaxis.set_major_formatter(FuncFormatter(lambda v,_:str(int(v)).replace('-','−')+'°'))
    ax.axhline(-180,ls='--',lw=1.4,color=ink)
    for name,color,lab in [('C',orange,'Codex'),('N',blue,'Neon')]:
        y=df.loc[1421:1427,f'{name}_CP_P_{n}'];edge=y[y< -180].index[0]
        ax.plot(y.index,y,marker='o',lw=2.5,ms=4,c=color,label=lab+s(' 普通',' plain'));ax.scatter(edge,y[edge],s=135,c=color,ec=paper,zorder=6)
        dx,dy=((-15,-30) if edge==1423 else (5,23) if edge==1424 else (-12,-29))
        ax.annotate(str(edge),(edge,y[edge]),xytext=(dx,dy),textcoords='offset points',color=color,fontsize=13,weight='bold')
    for m in 'CN':
        y=df.loc[1421:1427,f'{m}_CP_K_{n}']
        ax.plot(y.index,y,ls=':',lw=2.4,c=teal,label=s('双方补偿','Both compensated') if m=='C' else None)
    ax.set_xlabel(s('全局段界编号','Global edge index'),labelpad=8)
 fig.legend(*axes[0].get_legend_handles_labels(),loc='lower center',bbox_to_anchor=(.5,.018),frameon=False,ncol=3,columnspacing=3)
 fig.savefig('figures/compare.'+lang+'.png',dpi=160);plt.close(fig)
