"""Offline visuals using only matched rows from this review."""
from common import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator,NullLocator
ink='#112e40';grey='#486776';rule='#d6e1e7';colors=['#086e7a','#b34d18']
plt.rcParams.update({'axes.spines.right':False,'axes.spines.top':False,'axes.spines.left':False,'axes.edgecolor':rule,'text.color':ink,'xtick.color':grey,'ytick.color':grey,'axes.labelcolor':grey,'font.size':11,'axes.unicode_minus':False})
def make(title,sub):
    f,ax=plt.subplots(1,2,figsize=(11.5,4.85))
    f.subplots_adjust(left=.065,right=.96,top=.70,bottom=.19,wspace=.29)
    f.text(.034,.91,title,weight='bold',size=17)
    f.text(.034,.83,sub,color=grey,fontsize=11)
    for a in ax:
        a.set_axisbelow(True);a.tick_params(axis='both',length=0,pad=7)
    return f,*ax
def heading(a,title):
    a.text(0,1.075,title,transform=a.transAxes,fontsize=12,weight='bold',ha='left')
def save(f,stem,foot):
    f.text(.034,.044,foot,color=grey,fontsize=10)
    f.savefig(Q/f'figures/{stem}.{lang}.png',dpi=155);plt.close(f)
def label(q,r):return q if zh else r
tr=read('contrasts_by_edge.csv');di=read('response.csv').query('t==1740')
for lang in ['zh','en']:
    zh=lang=='zh';plt.rcParams['font.family']=['Noto Sans CJK JP','DejaVu Sans'] if zh else 'DejaVu Sans'
    f,a,b=make(label('第 1720 段交接时，晚期角差的线索已经出现','A signature of the late gap is present by segment 1720'),
               label('同一条历史，换用两份交接状态。两套程序各自续算，每段 128,000 步。','Two handoff states per history, continued with both solvers at 128,000 steps per segment.'))
    heading(a,label('前 20 段  ·  间距相对起点的倍数','First 20 segments  ·  separation / initial'))
    heading(b,label('至第 1900 段  ·  两份状态的角差绝对值','Through 1900  ·  absolute angle gap'))
    a.set_yscale('log');a.set_ylim(.03,65);a.set_yticks([.05,.2,1,5,20,50],['0.05','0.2','1','5','20','50']);a.yaxis.set_minor_locator(NullLocator())
    a.set_xticks([1720,1725,1730,1735,1740]);a.set_xlim(1720,1743.5)
    a.axhline(1,color=grey,lw=1,ls=':')
    b.set_xticks([1720,1760,1800,1840,1880]);b.set_xlim(1720,1900);b.set_ylim(-1,41);b.set_yticks([0,10,20,30,40],['0°','10°','20°','30°','40°'])
    for a0 in (a,b):a0.grid(axis='y',color=rule,lw=.7)
    for k,seed in enumerate(seeds):
        for team in 'CN':
            z=tr.query('seed==@seed and epoch==1720 and effect=="source" and fixed==@team and other=="128000"')
            h=z[z.t<=1740];co=colors[k]
            a.plot(h.t,h.d/h.d.iloc[0],color=co,lw=2 if team=='C' else 1,ls='-' if team=='C' else '--',marker='o' if team=='C' else None,ms=3)
            b.plot(z.t,abs(z.angle),color=co,lw=1.9 if team=='C' else 1,ls='-' if team=='C' else '--')
        a.text(1740.5,h.d.iloc[-1]/h.d.iloc[0],['17.14','0.75'][k],va='center',color=co,weight='bold',fontsize=10)
        peak=z.iloc[abs(z.angle).argmax()];b.scatter([peak.t],[abs(peak.angle)],s=24,color=co,zorder=4)
        b.annotate(['C128   36.68°–36.69°','N96   0.069°–0.070°'][k],(peak.t,abs(peak.angle)),xytext=[(1739,35),(1739,6)][k],arrowprops=dict(arrowstyle='-',lw=.9,color=co),color=co,weight='bold',fontsize=10)
        a.text(.03+.18*k,.935,seed,color=co,weight='bold',transform=a.transAxes,fontsize=10)
    save(f,'relay',label('横轴为段界。左图用对数刻度，右图用正则角。两套续算曲线在此尺度下几乎重合。','Segment boundaries. Left uses a log scale. Right uses the canonical angle. Solver traces nearly overlap.'))
    f,a,b=make(label('同样大小的微扰，换一个方向会怎样？','How does the direction of a small offset matter?'),
               label('第 1740 段，合并两套程序、两个交接来源与两档步数。左右图的量不同。','At 1740, pooling both solvers, both sources and both step counts. Panels measure different quantities.'))
    heading(a,label('四轴均方根放大 S','RMS gain across four axes, S'))
    a.set_xlim(0,41600);a.set_ylim(-.65,1.68);a.set_xticks([0,10000,20000,30000,40000],['0','10k','20k','30k','40k']);a.set_yticks([]);a.grid(axis='x',color=rule)
    for k,s in enumerate(seeds):
        v=di[di.seed==s].S
        a.barh(1-k,v.median(),height=.39,color=colors[k])
        a.text(0,1-k+.29,s+'    '+str(f'{v.min():,.0f}–{v.max():,.0f}'),color=colors[k],fontsize=11,weight='bold')
    heading(b,label('重建实际差异的相对误差','Relative error reconstructing the gap'))
    b.set_xlim(-2,103);b.set_ylim(-.65,3.7);b.set_xticks([0,20,40,60,80,100],['0%','20%','40%','60%','80%','100%'])
    b.axvspan(0,20,color='#e8f3ec');b.axvline(20,ls='--',lw=1.4,color='#4a7960')
    b.set_yticks([3,2,1,0],['C128   10⁻⁸','C128   10⁻⁷','N96   10⁻⁸','N96   10⁻⁷'])
    for i,(seed,ep) in enumerate(product(seeds,epses)):
        y=3-i;v=100*di[(di.seed==seed)&(di.eps==ep)].res;co=colors[i//2]
        b.plot([v.min(),v.max()],[y,y],lw=2,color=co)
        b.scatter(v,np.full_like(v,y),s=25,color=co,alpha=.8)
        b.text(67 if i==3 else 25,y,f'{v.min():.2f}–{v.max():.2f}%',fontsize=10,ha='right' if i==3 else 'left',va='center',color=co,weight='bold')
    save(f,'axes',label('绿区为重建误差不超过 20% 的范围。N96 在大幅度下的八次重建全都超限。','Green marks the 20% tolerance. All eight N96 reconstructions at the larger offset exceed it.'))
