"""Audit graphics from the independently re-read samples. No image or stage inputs are modified."""
from base import *
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt,font_manager as fm
from matplotlib.ticker import ScalarFormatter
Path('figures').mkdir(exist_ok=True)
font=fm.FontProperties(fname='/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc').get_name()
ink='#132e43';blue='#185e95';sea='#00755e';muted='#405d70';red='#ac3f25';bg='#fbfcfa'
plt.rcParams.update({'font.family':['DejaVu Sans',font],'font.size':10.5,'figure.facecolor':bg,'axes.facecolor':bg,
                     'axes.titlecolor':ink,'axes.labelcolor':muted,'text.color':ink,'axes.edgecolor':'#b1bfc3',
                     'xtick.color':muted,'ytick.color':muted,'axes.spines.right':False,'axes.spines.top':False,
                     'legend.frameon':False,'axes.axisbelow':True,'legend.fontsize':10,'axes.titleweight':'bold'})
def make(title,head,foot):
    f,p=plt.subplots(1,2,figsize=(12.4,5.4));f.subplots_adjust(left=.082,right=.966,top=.73,bottom=.225,wspace=.265)
    f.text(.04,.932,head,fontsize=10,weight='bold',color=sea)
    f.text(.04,.845,title,fontsize=17,weight='bold')
    f.text(.04,.045,foot,fontsize=9.7,color=muted)
    for a in p:
        a.xaxis.set_major_formatter(ScalarFormatter(useOffset=False));a.grid(axis='y',lw=.72,color='#dbe2e4')
    return f,p
def finish(f,name):
    f.canvas.draw();rd=f.canvas.get_renderer()
    for t in list(f.texts)+[u for a in f.axes for u in (a._left_title,a.xaxis.label,a.yaxis.label)]:
        b=t.get_window_extent(rd);assert b.x0>=0 and b.x1<f.bbox.width and b.y0>=0 and b.y1<f.bbox.height,(t.get_text(),b)
    f.savefig(f'figures/{name}.{lang}.png',dpi=160)
    plt.close(f)
z=read('post-late.csv');b=read('B-boundaries.csv')
for lang in ('zh','en'):
    tr=lambda c,e:c if lang=='zh' else e
    f,(a,d)=make(tr('X 组两次短暂返回的证据有多强？','Two threshold visits on X have very different support'),
     tr('第十五阶段   /   B1    ·    短窗重放与逐步补算','STAGE 15    /    B1    ·    SHORT REPLAY AND POST-SEAL SAMPLING'),
     tr('纵轴为 180° 减去角度绝对值。虚线上方为界内。左图取封存样本，右图取事后逐步重放，零点分别为 1423.046875 和 1423.1009375。','Margin = 180° minus the absolute offset. Positive means inside. Time origins are 1423.046875 (sealed) and 1423.1009375 (post-seal).'))
    for side,col in [('C',blue),('N',sea)]:
        for n,ls,marker in [(96000,'--','o'),(128000,'-','s')]:
            v=load(L/f'B-{side}-X-{n}.npz');x=(v['t']-1423.046875)*H*365.25
            use=abs(x)<4
            kw=dict(color=col,ls=ls,marker=marker,lw=1.35,ms=3.5,markerfacecolor=bg if n==96000 else col,label=('Codex 'if side=='C' else 'Neon ')+str(n//1000)+'k')
            a.plot(x[use],180-abs(v['canonical'][use]),**kw)
            g=z[(z.team==side)&(z.n==n)&(z.obs=='velocity')]
            d.plot((g.t-1423.1009375)*H*365.25*24,g.margin,**kw)
    for ax in (a,d):
        ax.axhline(0,lw=1,color=red,ls='--');ax.set_ylabel(tr('界内余量 (°)','Inside margin (°)'))
    a.set_title(tr('正则角   /   四条记录均返回','Canonical angle   /   All four return'),loc='left',pad=12)
    a.set(xlabel=tr('相对时刻（天）','Relative time (days)'),xlim=(-1.1,2.7),ylim=(-7,3))
    d.set_title(tr('实际速度   /   只有 Neon 128k 返回','Velocity   /   Only Neon 128k returns'),loc='left',pad=12)
    d.set(xlabel=tr('相对时刻（小时）','Relative time (hours)'),xlim=(-10,10),ylim=(-.65,.10))
    f.legend(*a.get_legend_handles_labels(),loc='lower center',bbox_to_anchor=(.5,.068),ncol=4)
    finish(f,'brief')
    f,(a,d)=make(tr('延长窗内，两套程序对 D 组相位敏感性的判断不同','The two methods disagree on the size of the D gap'),
     tr('第十五阶段   /   B2    ·    同一程序内的 96k 与 128k 正则段界角差','STAGE 15    /    B2    ·    CANONICAL BOUNDARY GAPS WITHIN EACH PROGRAM'),
     tr('每个点是连续十个段界的最大绝对角差。虚线为 Neon 预登记的 10° 推翻条件。档间差不等于相对真解的误差。','Each point is the maximum over ten boundaries. Dashed line at the registered 10° threshold. A grid gap cannot measure true solution error.'))
    for ax,arm,ttl in [(a,'Y',tr('Y   /   只去掉 11∶2','Y   /   Remove 11∶2')),(d,'D',tr('D   /   去掉两项','D   /   Remove both'))]:
        for side,col,marker in [('C',blue,'o'),('N',sea,'s')]:
            k=b[(b.team==side)&(b.arm==arm)&(b.edge>1500)].pivot(index='edge',columns='n',values='can')
            gap=abs(k[96000]-k[128000])
            yy=gap.to_numpy().reshape(40,10).max(1)
            assert max(yy)==gap.max()
            ax.plot(np.arange(1505.5,1900,10),yy,color=col,marker=marker,markersize=4.2,lw=1.55,label='Codex' if side=='C'else 'Neon')
            ax.set_title(ttl,pad=12,loc='left')
        ax.axhline(10,color=red,ls='--',lw=1)
        ax.set(ylim=(-2,65),xlim=(1500,1900),xticks=[1500,1600,1700,1800,1900],xlabel=tr('段号','Segment'),ylabel=tr('跨步数最大角差 (°)','Maximum grid gap (°)'))
    f.legend(*a.get_legend_handles_labels(),loc='lower center',bbox_to_anchor=(.5,.068),ncol=2)
    finish(f,'long')
print('Four bilingual figure files checked')
