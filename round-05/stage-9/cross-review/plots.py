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
timing=pd.read_csv('timing.csv').query('clock=="raw"')
early=pd.read_csv('early.csv').query('arm=="Nr"')
ink='#11334a'
mint='#007867'
clay='#bc4a24'
mist='#e9f4f3'
def clean(ax):
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,labelcolor=grey,labelsize=10.5,pad=7)
    ax.set_axisbelow(True)
def title(fig,heading,deck):
    fig.text(.053,.935,heading,va='top',fontsize=18,weight='bold',color=ink)
    fig.text(.053,.862,deck,va='top',fontsize=11.5,color=grey)
for lang in ('zh','en'):
    tx=lambda zh,en:zh if lang=='zh' else en
    mpl.rcParams.update({'font.family':[fm.FontProperties(fname=regular).get_name(),'DejaVu Sans'] if lang=='zh' else ['DejaVu Sans'],
         'axes.unicode_minus':True,'text.color':ink,'axes.labelcolor':grey,'font.size':11})
    fig=plt.figure(figsize=(11,6.35))
    title(fig,tx('去掉 10∶2，早做和晚做的结果相反','Removing 10∶2 can advance or delay the first crossing'),
        tx('9 号初相  ·  每个起点比较四次计算，零线为各自重新积分的基线',
           'Phase 9   /   Four numerical settings at each start, each with its own recomputed baseline'))
    ax=fig.add_axes([.128,.17,.823,.548])
    clean(ax)
    ax.set_xlim(-950,850)
    ax.set_ylim(-.5,3.5)
    ax.set_yticks([3,2,1,0],labels=['1230','1300','1360','1381'],fontsize=12,weight='bold')
    ax.set_xticks(np.arange(-800,801,200))
    ax.xaxis.grid(True,color=grid,lw=.9)
    ax.axvline(0,color=ink,lw=1.3)
    handles=[Line2D([0],[0],lw=2,color=c,marker=m,markersize=7,label=label) for c,m,label in
           [(clay,'o',tx('突然去掉','Abrupt removal')),(mint,'D',tx('一段内渐退','One-segment ramp'))]]
    ax.legend(handles=handles,loc='lower center',bbox_to_anchor=(.51,1.015),frameon=False,ncol=2,columnspacing=2)
    ax.text(-.011,1.06,tx('起始段界','Start edge'),transform=ax.transAxes,ha='right',fontsize=10.5,color=grey)
    for y,s in zip([3,2,1,0],[1230,1300,1360,1381]):
        if y in [2,0]:ax.axhspan(y-.5,y+.5,color='#f5f8fa',zorder=-4,lw=0)
        for k,c,m,h in [('abrupt_yr',clay,'o',.165),('ramp_yr',mint,'D',-.165)]:
            t=timing[timing.start==s][k]
            lo,hi=t.min(),t.max()
            ax.plot([lo,hi],[y+h]*2,color=c,lw=3)
            ax.scatter(t,np.full(4,y+h),s=52,marker=m,facecolor=c,edgecolor='white',lw=.8,zorder=4)
            label=f'{lo:+.0f}' if hi==lo else f'{lo:+.0f} … {hi:+.0f}'
            side=1 if (hi< -350 or -30<hi<500) else -1
            ax.text(hi+32 if side==1 else lo-32,y+h,label.replace('-','−'),fontsize=11,ha='left' if side==1 else 'right',color=c,va='center',weight='bold')
    fig.text(.54,.069,tx('←  提前失锁（年）                    推迟失锁（年）  →',
        '←   Earlier loss (yr)                          Later loss (yr)   →'),ha='center',color=grey)
    fig.savefig(f'paired.{lang}.png',dpi=160)
    plt.close(fig)
    fig=plt.figure(figsize=(11,7.45))
    title(fig,tx('第 1230 段开始渐退，两条轨迹都曾回到界内','Both finer runs returned inside the limits after the 1230 ramp'),
        tx('线条连接各段界的外角偏移  ·  浅色带标出 ±180° 以内，圆点标出越线片段的起点',
           'Signed outer angle at saved edges. Shading marks ±180°. Dots mark the start of each excursion.'))
    for setting,bot,lo,hi,yl,top,yt,xt,tag,events in [
        ('tol13',.535,1358,1403,-330,330,[-180,0,180],[1360,1370,1380,1390,1400],
         tx('Neon  ·  容差 10⁻¹³   /   两次短暂越过上界，随后从下界离开','Neon  ·  tolerance 10⁻¹³   /   Two brief upper crossings, then an exit below'),[1366,1369,1397]),
        ('64000',.125,1380,1500,-260,810,[-180,0,180,450,720],[1380,1400,1420,1440,1460,1480,1500],
         tx('Codex  ·  每段 64,000 步   /   三次越过上界又返回，最后一个点仍在界内','Codex  ·  64,000 steps per segment   /   Three returns, including at the last edge'),[1393,1431,1499])]:
        ax=fig.add_axes([.108,bot,.832,.242])
        clean(ax)
        tr=early[early.setting==setting].set_index('edge')
        ax.set_xlim(lo,hi)
        ax.set_ylim(yl,top)
        ax.axhspan(-180,180,color=mist,linewidth=0)
        for deg in [-180,180]:ax.axhline(deg,lw=1,ls='--',color=mint)
        ax.set_title(tag,loc='left',fontsize=12.2,weight='bold',color=ink,pad=10)
        ax.plot(tr.index,tr.deg,color=blue,lw=1.8)
        ax.set_yticks(yt,labels=[str(i).replace('-','−')+'°' for i in yt])
        ax.set_xticks(xt)
        for i in events:
            val=tr.loc[i,'deg']
            ax.scatter(i,val,s=47,color=clay,zorder=3)
            dx=-5 if i==1366 or i==1499 else 5 if i==1369 else 0
            ax.annotate(str(i),(i,val),xytext=(dx,8 if val>0 else -18),textcoords='offset points',
                 ha=('right' if dx<0 else 'left' if dx>0 else 'center'),color=clay,weight='bold',fontsize=10)
    fig.text(.524,.028,tx('段界编号  ·  上下图时间与角度范围不同','Edge index   /   Time and angle scales differ between panels'),ha='center',color=grey)
    fig.savefig(f'windows.{lang}.png',dpi=160)
    plt.close(fig)
