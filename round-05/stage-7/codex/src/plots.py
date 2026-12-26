"""Bilingual reference plots. Never use shadow counts as independent phases."""
from maprun import H
import pandas as pd,numpy as np
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt, font_manager as fm
from matplotlib.ticker import FuncFormatter
from pathlib import Path
font='/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc'
if Path(font).exists():
    fm.fontManager.addfont(font)
    plt.rcParams['font.family']=fm.FontProperties(fname=font).get_name()
ink='#162f45';muted='#476172';blue='#305aa4';green='#047862';sand='#ad591f';purple='#88558b'
paper='#fcfdfc';line='#dee7e9'
plt.rcParams.update({'axes.spines.top':False,'axes.spines.right':False,'axes.spines.bottom':False,
    'axes.spines.left':False,'font.size':11,'text.color':ink,'xtick.color':muted,'ytick.color':muted,'figure.facecolor':paper,'axes.facecolor':paper})
p=pd.read_csv('results/pairs.csv');q=p[p.member=='ref'].copy();end=1500*H
d=pd.read_csv('results/events.csv');d=d[d.member=='ref']
for lang in ('zh','en'):
    def tr(a,b):return a if lang=='zh' else b
    fig=plt.figure(figsize=(10.6,6.8))
    fig.text(.05,.917,tr('改变同一个引力项，外角何时失锁？','When does the outer lock break?'),size=21,weight='bold')
    fig.text(.05,.86,tr('两套轨迹均取每段 64,000 步的历史与续算。横轴为模拟年。','Both histories and continuations use 64,000 steps per segment. Time in model years.'),size=11.5,color=muted)
    ax=fig.add_axes([.28,.18,.65,.60]);ax.set_xlim(19900,23500);ax.set_ylim(-.7,8.68)
    ax.set_xticks([20000,20500,21000,21500,22000,22500,23000])
    ax.set_yticks([]);ax.tick_params(length=0);ax.grid(axis='x',color=line)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x:,.0f}'))
    ax.axvline(end,color=muted,ls='--',lw=1)
    ax.axhline(4,color=line,lw=1.3)
    arms=['direct','half','off','sham']
    armname=tr(['原始引力','保留一半','去除目标项','假干预'],['Full gravity','Half weight','Term removed','Sham'])
    for j,ph in enumerate([0,15]):
        g=d[(d.phase==ph)&(d.n==64000)&(d.archive==64000)]
        ax.text(18700,6.5-j*5,tr(f'{ph} 号',f'P{ph}'),size=15,va='center',ha='left',weight='bold')
        for k,arm in enumerate(arms):
            y=8-j*5-k
            row=g[g.arm==arm].iloc[0]; e=row.raw
            color=[blue,sand,green,purple][k]
            ax.text(19790,y,armname[k],ha='right',va='center',size=11.5,color=color)
            x=row.cut if np.isnan(e) else e
            ax.hlines(y,19900,x,color=color,alpha=.74,lw=2)
            if np.isnan(e):
                ax.scatter(x,y,s=79,marker='>' if row.complete else 'x',color=color,zorder=4)
                lab=tr('截至终点仍锁定','Locked at cutoff') if row.complete else tr('提前停止','Stopped early')
                ax.text(x-130,y,lab,color=color,va='center',ha='right',bbox=dict(facecolor=paper,pad=1,edgecolor='none'))
            else:
                ax.scatter(e,y,s=57,color=color,zorder=4)
                ax.text(e+66,y,f'{e:,.0f}',va='center',color=color)
    fig.text(.05,.06,tr('圆点为首次失锁，三角形表示到第 23,245 年仍未观测到失锁。每行是一条参考轨迹。','Dots mark first unlock. Triangles indicate no observed unlock by year 23,245. Reference runs only.'),color=muted,size=10.8)
    fig.savefig(f'results/anchors.{lang}.png',dpi=156);plt.close(fig)
    if len(q)!=34:continue
    fig=plt.figure(figsize=(10.7,9.65))
    fig.text(.055,.937,tr('去除 11∶2 项后，失锁推迟了多久？','How much later was unlock after removal?'),size=20,weight='bold')
    fig.text(.055,.892,tr('三角形标出延迟下限（年），虚线为 1,500 年。左侧数字为假干预下的失锁次数。','Triangles show delay bounds in years. The dashed line marks 1,500 years.'),size=11.5,color=muted)
    xlo=min(1260,q.raw_delay.min()-110);xhi=max(2650,q.raw_delay.max()+175);dx=xhi-xlo
    ax=fig.add_axes([.30,.155,.65,.675])
    ax.set_xlim(xlo,xhi);ax.set_ylim(-.75,15.8);ax.set_yticks([])
    ax.tick_params(length=0,pad=9);ax.grid(axis='x',color=line)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x:,.0f}'))
    ax.axvline(1500,color=sand,lw=1.25,ls=(0,(4,3)))
    ax.axhline(13.025,color=line,lw=1.4)
    for i,ph in enumerate([0,15,1,2,3,4,5,6,8,9,10,11,12,13,14]):
        y=15-i-(1 if i>=2 else 0)
        block=q[q.phase==ph].sort_values(['archive','n'])
        ax.text(xlo-dx*.288,y,tr(f'{ph} 号',f'P{ph}'),color=ink,ha='right',va='center',size=12,weight='bold')
        ax.hlines(y,xlo,xhi,color=line,lw=.55)
        ax.text(xlo-dx*.17,y,f'{block.sham.count()}/{len(block)}',va='center',ha='center',color=muted,size=11)
        if i==0:
            ax.text(xlo-dx*.17,15.88,tr('假干预失锁','Sham losses'),va='bottom',ha='center',color=muted,size=10)
        missing=block.raw_delay.isna().sum()
        if missing:
            ax.text(xlo-dx*.06,y,tr(f'{missing} 未定',f'{missing} N/A'),va='center',ha='center',color=sand,size=10)
        for o,(_,r) in enumerate(block.iterrows()):
            off=[.294,.098,-.098,-.294][o] if i<2 else [.12,-.12][o]
            v=r.raw_delay
            c=blue if (r.n==32000 if i<2 else r.n==16000) else green
            if not r.complete or not r.eligible or not np.isfinite(v):

                continue
            mk={'lower':'>','upper':'<','observed':'o'}[r.raw_kind]
            ax.scatter(v,y+off,s=42 if mk!='o' else 33,marker=mk,color=c,lw=.55,zorder=3)
    fig.text(.056,.093,tr('未定表示原始引力与去项均保持锁定到终点，无法确定延迟。每个三角形代表一对参考轨迹。','N/A means both arms were still locked at the cutoff. Each triangle represents one reference pair.'),size=10.5,color=ink)
    fig.text(.056,.052,tr('蓝色为较粗步长，绿色为较细步长。上方两组各有两套历史，下方 13 组各有一套。','Blue and green indicate coarser and finer steps. The two primary phases use two histories each.'),size=10.5,color=muted)
    fig.savefig(f'results/delays.{lang}.png',dpi=150);plt.close(fig)
