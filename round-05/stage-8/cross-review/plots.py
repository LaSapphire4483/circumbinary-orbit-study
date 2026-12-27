"""Build bilingual charts for the review from saved summaries and decimated traces."""
from pathlib import Path
import numpy as np,pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.lines import Line2D
regular='/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc'
bold=regular.replace('Regular','Bold')
for name in [regular,bold]:
    if Path(name).exists():fm.fontManager.addfont(name)
navy='#163853';blue='#28599b';green='#007466';red='#bd4d26';grid='#dde6eb';grey='#52687b'
a=pd.read_csv('angles.csv')
raw=pd.read_csv('phase9.csv')
def select(p,w,arm='base'):
    x=pd.read_csv(f'traces/p{p}_{w}_{arm}_64000.csv.gz')
    r=a[(a.phase==p)&(a.window==w)&(a.arm==arm)&(a.n==64000)].iloc[0]
    return x,r
def prepare(ax):
    ax.set_axisbelow(True);ax.spines[['top','bottom','right','left']].set_visible(False)
    ax.tick_params(length=0,pad=5);ax.grid(axis='y',color=grid,linewidth=.8)
for lang in ('zh','en'):
    txt=lambda z,e:z if lang=='zh' else e
    mpl.rcParams.update({'font.family':[fm.FontProperties(fname=regular).get_name(),'DejaVu Sans'] if lang=='zh' else ['DejaVu Sans'],
      'axes.unicode_minus':True,'axes.labelcolor':grey,'text.color':navy,'xtick.color':grey,'ytick.color':grey,'font.size':11})
    f=plt.figure(figsize=(11,5.1))
    ax=f.add_axes([.21,.17,.69,.58]);prepare(ax);ax.grid(False);ax.grid(axis='x',color=grid)
    f.text(.035,.916,txt('9 号  ·  去掉 10∶2 后，减半 11∶2 带来的延迟更大','Phase 9   |   Halving 11∶2 has a larger effect without 10∶2'),weight='bold',fontsize=18)
    f.text(.035,.838,txt('每行比较相同算法下的两次延迟。箭头表示计算截止时仍未失锁，只能给出下限。','Each row compares two delays using the same method. Arrows mark lower bounds at cutoff.'),color=grey,fontsize=11.5)
    labs=['Neon   10⁻¹²','Neon   10⁻¹³','Codex   32k','Codex   64k','Codex   128k*']
    for i,row in enumerate(raw.itertuples()):
        y=4-i
        ax.plot([row.on,row.off],[y,y],lw=3,color='#cad8df',zorder=2)
        ax.scatter([row.on],[y],s=92,facecolor=blue,edgecolor='white',zorder=4)
        ax.scatter([row.off],[y],s=94,marker='D',facecolor=green,edgecolor='white',zorder=4)
        ax.text(row.on-85,y,f'{row.on:,.0f}',ha='right',va='center',fontsize=11,color=blue)
        low=row.kind=='lower'
        ax.text(row.off+86,y-.01,(f'>{np.floor(row.off*10)/10:,.1f}' if low else f'{row.off:,.1f}'),ha='left',va='center',fontsize=10,color=green)
        if low:ax.annotate('',(row.off+73,y),(row.off+4,y),arrowprops=dict(arrowstyle='->',lw=1.6,color=green))
        ax.text(.5*(row.on+row.off),y+.11,(f'>{np.floor(row.difference*10)/10:,.1f}' if low else f'+{row.difference:,.1f}'),va='bottom',ha='center',fontsize=11,weight='bold')
    ax.set(xlim=(0,3000),ylim=(-.48,4.65));ax.set_yticks(range(5),labs[::-1]);ax.set_xticks(range(0,3001,500))
    ax.text(3110,-.96,txt('年','yr'),ha='left',va='center',color=grey)
    f.text(.04,.048,'●  '+txt('保留 10∶2','10∶2 present'),color=blue);f.text(.255,.048,'◆  '+txt('去掉 10∶2','10∶2 removed'),color=green)
    f.text(.52,.048,txt('*  交换前追加复算。中间数字为两次延迟之差。','* Follow-up before exchange. Middle labels show differences.'),color=grey,fontsize=10)
    f.savefig('paired.'+lang+'.png',dpi=175);plt.close(f)
    f,axes=plt.subplots(2,3,figsize=(12,6.6),gridspec_kw={'top':.761,'bottom':.16,'left':.114,'right':.96,'hspace':.48,'wspace':.34})
    f.text(.026,.925,txt('失锁前，11∶2 共振角究竟转了几圈？','How far did the 11∶2 angle turn before the outer lock broke?'),fontsize=18,weight='bold')
    f.text(.026,.868,txt('两组窗口都长约 62 年，均取原引力轨道。浅线为原信号，深线为半年滑动平均。标注为未平滑净转数。','Both windows span about 62 years on each baseline. Dark lines show 0.5-year means. Labels give raw net turns.'),fontsize=11.5,color=grey)
    for j,p in enumerate((1,6,9)):
        for i,w in enumerate(('published','last')):
            ax=axes[i,j];prepare(ax);x,r=select(p,w);c=blue if i==0 else green
            ax.plot(x.t,x.turns,lw=.55,color=c,alpha=.28)
            ax.plot(x.t,x.sm,lw=1.7,color=c)
            ax.set_xlim(0,62);ax.set_xticks([0,15,30,45,60])
            if i==j==0:ax.set_ylim(-2,18);ax.set_yticks([0,5,10,15])
            else:
                mid=.5*(x.turns.max()+x.turns.min());ax.set_ylim(mid-.82,mid+.82)
                ax.yaxis.set_major_locator(mpl.ticker.MultipleLocator(.5))
            ax.axhline(0,lw=.8,ls='--',color=grey,alpha=.7)
            if i==0:ax.set_title(txt(f'{p} 号  ·  提前 {r.gap_yr:.1f} 年结束',f'Phase {p}  ·  ends {r.gap_yr:.1f} yr early'),fontsize=11.5,weight='bold',pad=10,color=navy)
            else:ax.set_title(txt(f'第 {int(r["first"])}–{int(r.end)} 段  ·  止于失锁',f'Edges {int(r["first"])}–{int(r.end)}  ·  ends at loss'),fontsize=11,weight='bold',pad=10,color=navy)
            ax.text(.97,.925,f'{r.turns11:+.3f}',ha='right',va='top',transform=ax.transAxes,weight='bold',color=c,fontsize=12,bbox=dict(boxstyle='round,pad=.16',fc='white',ec='none',alpha=.93))
            if j==0:ax.set_ylabel(txt('原窗口 · 圈','Original · turns') if i==0 else txt('末四段 · 圈','Last four · turns'),fontsize=11,labelpad=10)
    f.text(.54,.074,txt('距各自窗口起点的年数','Years since the start of each window'),ha='center',fontsize=11,color=grey)
    f.text(.026,.021,txt('注意左上图的纵轴。净转数接近零时，角度仍可能大幅摆动。每段 64,000 步。','Note the upper-left scale. Large swings are possible even when net winding is close to zero. 64,000 steps per segment.'),fontsize=10,color=grey)
    f.savefig('windows.'+lang+'.png',dpi=175);plt.close(f)
