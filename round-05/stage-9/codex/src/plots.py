from pathlib import Path
import numpy as np,pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.lines import Line2D
ttc='/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc'
ink='#143853';light='#547083';grid='#d8e4ec';green='#007969';blue='#225e9f';red='#c64821';amber='#be841a'
events=pd.read_csv('part2/events.csv')
b=pd.read_csv('part2/pairs.csv');raw=b[b['mode']=='raw']
d=pd.read_csv('part2/trajectory.csv.gz')
w=pd.read_csv('part2/width.csv')
starts=[1230,1300,1360,1381]
def prep(ax):
    ax.spines[:].set_visible(False);ax.tick_params(length=0,pad=6)
    ax.grid(axis='y',color=grid,linewidth=.8);ax.set_axisbelow(True)
def save(name):
    plt.savefig(name+'.'+lang+'.png',dpi=164,bbox_inches='tight',pad_inches=.21);plt.close()
for lang in ('zh','en'):
    tr=lambda a,b:a if lang=='zh'else b
    mpl.rcParams.update({'font.family':[fm.FontProperties(fname=ttc).get_name(),'DejaVu Sans'] if lang=='zh' else ['DejaVu Sans'],
      'axes.unicode_minus':True,'axes.labelcolor':light,'text.color':ink,'xtick.color':light,'ytick.color':light,'font.size':11})
    fig,axes=plt.subplots(1,3,figsize=(12,5.4),sharey=True)
    fig.subplots_adjust(top=.735,bottom=.20,wspace=.13,left=.105,right=.983)
    fig.text(.02,.925,tr('9 号  ·  在四个不同时刻改变 10∶2 引力项','Phase 9   |   Changing the 10∶2 term at four different times'),weight='bold',fontsize=18)
    fig.text(.02,.842,tr('纵轴为相对同一起点原引力轨迹的失锁时差。零线上方更晚，下方更早。两种符号代表两档积分精度。','Time relative to each matched baseline. Above zero means later loss, below means earlier. Symbols show two resolutions.'),fontsize=11.5,color=light)
    scale=max(300,abs(raw[raw.arm.isin(['N','Nr','S'])].years).max()*1.38)
    for ax,g,topic in zip(axes,['N','Nr','S'],[tr('突然去掉','Abrupt removal'),tr('一段内逐渐去掉','One-segment ramp'),tr('同振幅失谐对照','Detuned control')]):
        prep(ax);ax.set_title(topic,fontsize=13,color=ink,weight='bold')
        ax.axhline(0,c=ink,lw=1.1);ax.set_xlim(-.54,3.54)
        ax.set_xticks(range(4),[str(x)for x in starts]);ax.set_ylim(-scale,scale)
        for i,s in enumerate(starts):
            for n,dx,clr,marker in [(32000,-.13,blue,'o'),(64000,.13,green,'D')]:
                r=raw[(raw.start==s)&(raw.n==n)&(raw.arm==g)].iloc[0]
                val=r.years
                if not np.isfinite(val):
                    ax.text(i+dx,0,'?',ha='center',color=clr);continue
                ax.plot([i+dx,i+dx],[0,val],color=clr,lw=3,alpha=.65)
                ax.scatter(i+dx,val,s=55,facecolor=clr,edgecolor='white',marker=marker,zorder=3)
                if r.kind!='observed':
                    sig=1 if r.kind=='lower'else -1
                    ax.annotate('',xy=(i+dx,val+sig*.17*scale),xytext=(i+dx,val),arrowprops=dict(arrowstyle='->',color=clr,lw=1.6))
    axes[0].set_ylabel(tr('失锁时差（年）','Time difference (yr)'))
    fig.text(.53,.105,tr('分支起点（全局段界）','Intervention start (edge)'),ha='center',color=light)
    fig.text(.02,.026,'●  '+tr('每段 32,000 步','32,000 steps per segment'),color=blue)
    fig.text(.35,.026,'◆  '+tr('每段 64,000 步','64,000 steps per segment'),color=green)
    fig.text(.975,.026,tr('四个起点来自同一条轨迹','Four starts on one trajectory'),ha='right',color=light)
    save('part2/timing')
    fig,axes=plt.subplots(2,2,figsize=(12,7.6),sharex=False)
    fig.subplots_adjust(hspace=.43,wspace=.18,left=.1,right=.97,top=.79,bottom=.16)
    fig.text(.028,.927,tr('早期和晚期切换后，外角何时越线？','When does the outer angle cross after an early or a late switch?'),weight='bold',fontsize=17)
    fig.text(.028,.849,tr('每条曲线止于首次越线或最后一个有效段界。虚线是 180° 门槛，竖线是原档案越线段界 1385。','Traces stop at the first loss or last valid edge. Dashed line at 180°. Vertical line at the archived loss edge, 1385.'),color=light)
    for ix,s in enumerate((1230,1381)):
        for j,n in enumerate((32000,64000)):
            ax=axes[ix,j];prep(ax)
            ax.axhline(180,color=ink,ls='--',lw=1);ax.axvline(1385,c=light,alpha=.6,ls=':',lw=1.1)
            ax.set_title(tr(f'段界 {s} 切换 · 每段 {n//1000}k 步',f'Start {s} · {n//1000}k steps per segment'),fontsize=12,color=ink,weight='bold')
            for g,c in [('Nr',amber),('N',red),('B',blue)]:
                q=d[(d.start==s)&(d.n==n)&(d.arm==g)]
                r=events[(events.start==s)&(events.n==n)&(events.arm==g)].iloc[0]
                if r.hit>0:q=q[q.edge<=r.hit]
                ax.plot(q.edge,abs(q.outer),lw=1.5,color=c)
                if len(q):ax.scatter(q.edge.iloc[-1],abs(q.outer.iloc[-1]),s=45,facecolor=c if r.hit>0 else 'white',edgecolor=c)
            ax.set_ylim(bottom=0);ax.xaxis.set_major_locator(mpl.ticker.MaxNLocator(nbins=6,integer=True))
            if j==0:ax.set_ylabel(tr('外角偏移绝对值（度）','Absolute offset (deg)'))
    for pos,(cap,c)in zip([.02,.27,.507],[(tr('原引力','Baseline'),blue),(tr('突然去掉 10','Abrupt 10 off'),red),(tr('渐变去掉 10','Ramped 10 off'),amber)]):
        fig.text(pos,.04,'●  '+cap,color=c)
    fig.text(.97,.04,tr('横轴为全局段界','Horizontal axis in edges'),color=light,ha='right')
    save('part2/traces')
