"""Bilingual plots from registered coefficient definitions and recorded edges."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt,font_manager as fm
from shapes import profile,slope,EPS,H
family=fm.FontProperties(fname='/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc').get_name()
ink='#16364d';grey='#4c6774';grid='#d6e3e8';mint='#007766';orange='#be5023';blue='#265a9d'
colors=[blue,mint,orange]
events=pd.read_csv('part2/events.csv')
records=pd.read_csv('part2/segments.csv.gz')
def decorate(a):
    a.spines[:].set_visible(False)
    a.tick_params(length=0,pad=7,labelcolor=grey,labelsize=10.5)
    a.grid(axis='y',lw=.8,color=grid)
    a.set_axisbelow(True)
def heading(f,main,sub):
    f.text(.053,.939,main,fontsize=18,weight='bold',va='top')
    f.text(.053,.837,sub,fontsize=11,color=grey,va='top')
u=np.linspace(0,1,1001)
for lang in ['zh','en']:
    tr=lambda a,b:a if lang=='zh' else b
    mpl.rcParams.update({'font.family':[family,'DejaVu Sans'] if lang=='zh' else 'DejaVu Sans','text.color':ink,'axes.labelcolor':grey})
    fig=plt.figure(figsize=(11.5,5.5))
    heading(fig,tr('同一中点、相同最大斜率，改变渐退曲线','Varying shape at a fixed midpoint and peak slope'),
        tr('左图为相对半余弦的移除比例差。右图为相对渐退进度的变化率。','Left, difference from the cosine ramp. Right, rate per unit ramp progress.'))
    a,b=[fig.add_axes([x,.194,.367,.465]) for x in (.097,.579)]
    labs=['ε = −0.30',tr('半余弦','Cosine'),'ε = +0.30']
    for j,((shape,e),c) in enumerate(zip(EPS.items(),colors)):
        a.plot(u,100*(profile(u,e)-profile(u,0)),color=c,lw=2.4,label=labs[j])
        b.plot(u,slope(u,e),lw=2.2,color=c)
    for ax in [a,b]:
        decorate(ax)
        ax.set_xlim(0,1)
        ax.set_xticks([0,.25,.5,.75,1],labels=['0','25%','50%','75%','100%'])
        ax.set_xlabel(tr('渐退进度','Progress through ramp'),labelpad=9)
        ax.axvline(.5,color=grey,lw=.75,ls=':')
    a.set_ylabel(tr('差值（百分点）','Difference (percentage points)'))
    b.set_ylabel(tr('移除比例的变化率','Removal rate'))
    b.set_ylim(-.04,1.72)
    fig.legend(*a.get_legend_handles_labels(),ncol=3,frameon=False,loc='center',bbox_to_anchor=(.5,.723))
    fig.savefig(f'figures/shapes.{lang}.png',dpi=155);plt.close(fig)
    fig=plt.figure(figsize=(11.5,6.8))
    heading(fig,tr('移除历时与形状共同影响首次越线','First crossing depends on duration and shape'),
        tr('V1 · 第 9 号初相    全部中点固定在 1300.5。虚线为原引力组，横轴为段界编号。',
        'Phase 9, V1. All midpoints at 1300.5. The dashed line marks the unmodified crossing.'))
    a=fig.add_axes([.245,.18,.67,.555]);decorate(a)
    a.set_yticks([])
    a.set_xlim(1376,1410);a.set_ylim(-.7,6.75)
    a.xaxis.grid(True,color=grid,lw=.65)
    a.set_xticks([1380,1384,1390,1395,1400,1406])
    get=lambda key:events[events.key==key].raw.unique().item()
    origin=get('base');a.axvline(origin,color=grey,lw=1.15,ls='--')
    for k,top,label in [('q',5.5,tr('四分之一段','¼ segment')),('h',1.9,tr('半段','½ segment'))]:
        a.text(-.28,top+.72,label,transform=a.get_yaxis_transform(),weight='bold',fontsize=12.5)
        for i,key in enumerate(EPS):
            y=top-i
            val=get(k+key);color=colors[i]
            a.text(-.04,y,labs[i],transform=a.get_yaxis_transform(),ha='right',va='center',color=color,fontsize=11)
            a.plot([origin,val],[y,y],lw=3,color=color,solid_capstyle='round')
            a.scatter(val,y,color=color,s=62,zorder=3)
            a.text(val+.55 if val>origin else val-.55,y,str(val),ha='left' if val>origin else 'right',va='center',color=color,weight='bold',fontsize=11)
    fig.text(.053,.052,tr('每段 48,000 和 96,000 步在图内各点的读数相同。每段约 15.497 年。',
        'Both grids agree at every point shown. One segment spans about 15.497 years.'),color=grey,fontsize=10.8)
    fig.savefig(f'figures/events.{lang}.png',dpi=155);plt.close(fig)
