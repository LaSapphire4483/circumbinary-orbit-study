"""Figures from already classified time series. No counts are derived from drawing samples."""
import matplotlib
matplotlib.use('Agg')
import pandas as pd,numpy as np
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.ticker import ScalarFormatter
from pathlib import Path
Path('figures').mkdir(exist_ok=True)
ink='#142e45';muted='#4d657d';sea='#007866';orange='#b34523';light='#9fb4c4';blue='#275aa6';bg='#fafbf9'
H=15.496846586151104
data=pd.read_csv('display.csv.gz')
edges=pd.read_csv('edges.csv')
short=pd.read_csv('detail-extra.csv')
cad=pd.read_csv('cadences.csv')
font=fm.FontProperties(fname='/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc').get_name()
plt.rcParams.update({'font.family':['DejaVu Sans',font],'font.size':10.3,'axes.labelcolor':muted,'axes.titlecolor':ink,
 'axes.titleweight':'semibold','axes.titlesize':12,'axes.titlepad':12,'axes.spines.top':False,'axes.spines.right':False,
 'axes.edgecolor':'#adbcc7','text.color':ink,'xtick.color':muted,'ytick.color':muted,'axes.facecolor':bg,'figure.facecolor':bg,
 'legend.frameon':False,'legend.fontsize':9.4,'legend.handlelength':1.6,'legend.borderpad':.2,'axes.axisbelow':True,'path.simplify':False})
def prepare(title,caption,tag,note):
    fig,ax=plt.subplots(2,2,figsize=(12.6,8.45))
    fig.subplots_adjust(left=.083,right=.971,top=.795,bottom=.144,wspace=.245,hspace=.56)
    fig.text(.045,.95,'R05    /    15      +      '+tag,weight='bold',color=sea,size=10)
    fig.text(.045,.902,title,size=18,weight='bold')
    fig.text(.045,.861,caption,size=11,color=muted)
    fig.text(.045,.036,note,size=10,color=muted)
    for a in ax.flat:
        a.grid(axis='y',color='#dce4e7',linewidth=.75)
        a.xaxis.set_major_formatter(ScalarFormatter(useOffset=False))
        a.tick_params(length=3,pad=5)
    return fig,ax
def finish(fig,name):
    fig.canvas.draw();re=fig.canvas.get_renderer()
    for t in fig.texts+[x for a in fig.axes for x in [a._left_title,a.xaxis.label,a.yaxis.label]]:
        bb=t.get_window_extent(re)
        assert bb.x0>=0 and bb.x1<fig.bbox.width and bb.y0>=0 and bb.y1<fig.bbox.height,(bb,t.get_text())
    fig.savefig('figures/'+name+'.'+lang+'.png',dpi=165)
    plt.close(fig)
def ref(a,l):
    a.axhline(l,color=orange,lw=1,ls=(0,(5,3)),zorder=2)
for lang in ('zh','en'):
    def tr(c,e):return c if lang=='zh'else e
    seg=tr('段号','Segment coordinate')
    ang=tr('外角偏离 (°)','Angular offset (°)')
    f,ax=prepare(tr('短暂返回与整体漂移可以同时出现','Brief returns occur within a continuing drift'),
       tr('上排为每段 128,000 步的正则读数。圆点是旧采样，深色曲线为五个参考周期的居中平均。','Canonical offsets at 128,000 steps per segment. Dots mark the old sampling grid. Dark lines show the five-period mean.'),
       'B1     /     F  +  X',tr('虚线标出 −180°。上排原角绘图取每八点之一，事件计数使用各档全部样本。右下使用完整密采样。','Dashed line at −180°. Top rows show every eighth raw point. Counts use all samples at each rate. Lower right uses the full dense grid.'))
    for a,arm,label,col,mid in [(ax[0,0],'full',tr('F    原引力','F    Full gravity'),sea,1383.33),(ax[0,1],'drop10',tr('X    去掉 10∶2','X    Remove 10∶2'),blue,1422.77)]:
        z=data[(data.arm==arm)&(data.n==128000)]
        k=z
        a.plot(k.coordinate,k.angle,color=light,lw=.75,alpha=.85)
        ref(a,-180)
        a.plot(k.coordinate,k.mean5,color=col,lw=2.2)
        # A 4000/H rendering cannot include all 64 samples. Reconstruct the original dots from raw inputs below.
        from measure import library,grid,dense_bg,prepare as recover,spec
        s,l,m=spec[arm];lib=library()
        rawangle=recover(lib,arm,128000,dense_bg(lib,s,l,m))[3]
        dots=rawangle[::m//64];a.scatter(s+np.arange(len(dots))/64,dots,color=ink,s=12,zorder=4,edgecolors=bg,linewidths=.3)
        a.set_xlim(mid-.52,mid+.52);a.set_ylim(-250,-110)
        a.set_xticks(np.arange(np.ceil((mid-.52)*5),np.floor((mid+.52)*5)+1)/5)
        a.set(xlabel=seg,ylabel=ang);a.set_title(label,loc='left')
    a=ax[1,0]
    a.set_title(tr('C    采样密度与返回次数','C    Return counts depend on sampling'),loc='left')
    for arm,col,label in [('full',sea,'F'),('drop10',blue,'X')]:
        for n,ls,mark in [(96000,'--','o'),(128000,'-','s')]:
            r=cad[(cad.arm==arm)&(cad.n==n)&(cad.observer=='canonical')&(cad.filter_P0==0)]
            a.plot(range(5),r.returns,color=col,ls=ls,marker=mark,markersize=5,lw=1.6,markerfacecolor=bg if n==128000 else col,label=label+'  '+str(n//1000)+'k')
    a.set_xticks(range(5),['64','2k','8k','16k','32k']);a.set_ylim(0,114);a.legend(loc='lower right',ncol=2)
    a.set(xlabel=tr('每段采样数','Samples per segment'),ylabel=tr('返回次数','Returns'))
    a=ax[1,1];a.set_title(tr('D    放大 X 在 1423.046875 的返回','D    X near the return at 1423.046875'),loc='left')
    ref(a,-180)
    for n,col,ls in [(96000,sea,'--'),(128000,blue,'-')]:
        w=short[short.n==n]
        a.plot((w.t-1423.046875)*H*365.25,w.angle,color=col,ls=ls,marker='.',lw=1.25,ms=4,label=str(n//1000)+'k')
    a.axvline(0,color=ink,lw=.9,ls=':');a.set(xlim=(-2,4),ylim=(-193,-176),xlabel=tr('相对旧采样点的天数','Days from the archived sample'),ylabel=ang)
    a.legend(loc='lower center',ncol=2)
    finish(f,'compare')
    f,ax=prepare(tr('延长观察窗中的角度与跨步数差异','Angles and grid differences in the longer window'),
      tr('上排为 128k 正则角在每段内的范围，下排为 96k 与 128k 在对应段界的绝对差。','Top panels show the range of canonical offsets per segment at 128k. Bottom panels compare the two integration grids at boundaries.'),
      'B2     /     Y  +  D',tr('上排每段取 64 点展示，正式诊断另用 256 点。虚线标出 ±180°。跨步数差异不能给出相对真解的误差。','Top envelopes use 64 samples per segment. The study also tests 256. Dashed limits mark ±180°. Grid gaps do not bound true errors.'))
    for j,(arm,title,col) in enumerate([('drop11',tr('Y    去掉 11∶2','Y    Remove 11∶2'),sea),('both',tr('D    同时去掉两项','D    Remove both terms'),blue)]):
        a=ax[0,j];a.set_title(title,loc='left')
        p=data[(data.arm==arm)&(data.n==128000)].angle.values[1:].reshape(400,64)
        xx=np.arange(1500.5,1900)
        a.fill_between(xx,p.min(1),p.max(1),color=col,alpha=.27)
        a.plot(xx,p.mean(1),color=col,lw=1)
        a.set_ylabel(ang);a.set_ylim(-206,206);a.set_yticks([-180,-90,0,90,180]);ref(a,180);ref(a,-180)
        a=ax[1,j];k=edges[(edges.arm==arm)&(edges.edge>=1500)].pivot(index='edge',columns='n',values='angle')
        gap=(k[96000]-k[128000]).abs()
        a.plot(k.index,gap,color=col,lw=.88)
        x=int(gap.idxmax());y=gap.max()
        a.set_title(tr('段界角差峰值','Largest boundary gap')+'    '+f'{y:.2f}°   /   '+str(x),loc='left')
        a.scatter([x],[y],color=orange,s=32,zorder=4,edgecolor=bg,lw=.7)
        a.set_ylim(0,40);a.set_ylabel(tr('档间绝对角差 (°)','Absolute grid gap (°)'))
        for aa in ax[:,j]:
            aa.set_xlim(1500,1900);aa.set_xticks([1500,1600,1700,1800,1900]);aa.set_xlabel(seg)
    finish(f,'trace')
print('Bilingual figures verified')
