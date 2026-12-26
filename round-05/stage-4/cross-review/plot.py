"""Bilingual scientific timeline keyed to paired_events.csv."""
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from pathlib import Path
p=pd.read_csv('paired_events.csv').query("mask=='all' and G_limit==0.01 and window=='full'").set_index(['case','sign'])
for f in ['Regular','Bold']:
    a=Path('/usr/share/fonts/opentype/noto/NotoSansCJK-'+f+'.ttc')
    if a.exists():font_manager.fontManager.addfont(a)
dark='#102E46';grey='#425E71';teal='#00796E';rust='#BF4D17'
for lang in ['zh','en']:
    def tr(z,en): return z if lang=='zh' else en
    plt.rcParams.update({'font.family':tr('Noto Sans CJK JP','DejaVu Sans'),'text.color':dark,'axes.unicode_minus':False})
    fig=plt.figure(figsize=(11.4,7.1),facecolor='#FBFCFD')
    ax=fig.add_axes([.235,.21,.617,.58],facecolor='#FBFCFD')
    ax.set_axisbelow(True)
    ax.set_xlim(13500,22500);ax.set_ylim(-.6,10.6)
    for s in ax.spines.values():s.set_visible(False)
    ax.set_xticks(np.arange(14000,22001,1000),[f'{k:,}' for k in range(14000,22001,1000)],fontsize=10)
    ax.set_yticks([]); ax.tick_params(axis='x',length=0,pad=8,labelcolor=grey)
    ax.grid(axis='x',color='#DFE7EB',lw=1)
    fig.text(.043,.927,tr('从 15 米的初始偏移到两次分离','Two milestones after a 15-metre initial offset'),fontsize=21,fontweight='bold')
    fig.text(.044,.871,tr('7 号初相  /  外伴轨道半长轴 4 AU  /  每种设置各做一次正向和负向偏移','Phase 7   /   4 AU companion   /   Each setup repeats the same case with opposite shifts'),fontsize=11.3,color=grey)
    fig.text(.243,.813,tr('●  同时刻位置差超过 0.1 AU','●  Distance exceeds 0.1 AU'),color=teal,fontweight='bold',fontsize=10.3)
    fig.text(.529,.813,tr('◆  同方位半径差超过 1%','◆  Radial mismatch exceeds 1%'),color=rust,fontweight='bold',fontsize=10.3)
    fig.text(.933,.813,tr('间隔（年）','Lag (yr)'),ha='right',fontsize=10.3,fontweight='bold')
    names=[('whfast_dt','Neon   WHFast'),('whfast_dt2','Neon   WHFast ½'),('ias15','Neon   IAS15'),('codex_coarse',tr('Codex   粗步长','Codex   coarse')),('codex_fine',tr('Codex   细步长','Codex   fine'))]
    for i,(tag,label) in enumerate(names):
        y=9.7-2.25*i
        if i: ax.axhline(y+1.1,xmin=0,xmax=1,color='#DFE7EB',lw=.7)
        ax.text(-.042,y,label,ha='right',va='center',transform=ax.get_yaxis_transform(),fontsize=10.4,fontweight='bold')
        for j,sg in enumerate(['+','-']):
            z=p.loc[(tag,sg)];a=z.D_year;b=z.G_year;yy=y+.42-.84*j
            ax.text(-.006,yy,sg if j==0 else '−',ha='right',va='center',transform=ax.get_yaxis_transform(),fontsize=11,color=grey)
            ax.plot([a,b],[yy,yy],lw=2.4,color='#9AB5BE',solid_capstyle='round')
            ax.scatter(a,yy,s=54,c=teal,zorder=4)
            ax.scatter(b,yy,s=51,c=rust,zorder=4,marker='D')
            ax.text(a-154,yy,f'{a:,.0f}',ha='right',va='center',fontsize=10.1,color=teal)
            ax.text(b+154,yy,f'{b:,.0f}',ha='left',va='center',fontsize=10.1,color=rust)
            ax.text(1.12,yy,f'{b-a:,.0f}',transform=ax.get_yaxis_transform(),ha='right',va='center',fontsize=10.4,fontweight='bold')
    ax.set_xlabel(tr('自模拟开始的年数','Years since start'),fontsize=10.4,color=grey,labelpad=8)
    fig.text(.044,.081,tr('按相同判据复核。每组约 77.5 年，连续三组超过门槛，取第一组中点。同方位半径差以目标半径归一化。','First of three consecutive groups (77.5 yr each), dated at the first midpoint. RMS radius differences use the target radius.'),fontsize=9.2,color=grey)
    fig.text(.044,.043,tr('Neon 的轨迹按分段存档重建。十行共用同一初相，不能当作十个独立样本。各时间与间隔分别取整。','Neon trajectories reconstructed segment by segment. These ten rows share a single initial phase. Values rounded separately.'),fontsize=9.2,color=grey)
    fig.savefig('timeline.'+lang+'.png',dpi=170)
    plt.close(fig)
