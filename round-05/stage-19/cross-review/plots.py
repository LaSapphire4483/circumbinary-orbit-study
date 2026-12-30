from support import *
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
ink='#122e43';slate='#355567';gray='#d8e3e5';teal='#00766d';orange='#bd4d23';indigo='#503e90'
mpl.rcParams.update({'font.family':['DejaVu Sans','Noto Sans CJK JP'],'font.size':11,'axes.labelcolor':ink,'text.color':ink,'xtick.color':slate,'ytick.color':slate,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False,'axes.unicode_minus':False,'axes.axisbelow':True,'xtick.major.size':0,'ytick.major.size':0,'figure.facecolor':'white'})
def text(x,y,s,size=12,color=ink,**kw):fig.text(x,y,s,fontsize=size,color=color,**kw)
def output(stem):
    fig.savefig('figures/'+stem+'.'+lang+'.png',dpi=155);plt.close(fig)
Path('figures').mkdir(exist_ok=True)
q=read('posthoc_interval.csv').query("team=='C' and window=='late' and n==128000")
traces={};epoch=1729+np.arange(12801)/6400
for j in (2,3):
    with np.load(CO/f'raw/Y_{j}_128000.npz')as z:
        x=pre(z['samples'][8,-1],stack(z['extra']))
    M=(x[:,1:5]/units).transpose(0,2,1)
    t,n,w,a=directions(j);A=M@t*np.sqrt(1-a*a);B=M@n*a
    g=mag(x[:,5]/units);dg=mag(A)-mag(B);ang=np.sqrt(mag(A)*mag(B))*mag(A/mag(A)[:,None]+B/mag(B)[:,None])
    traces[j]=(g,dg,ang)
for lang in ['zh','en']:
    zh=lang=='zh'
    fig=plt.figure(figsize=(10.8,6.05))
    text(.06,.904,'相同的原始权重，还能抵消 98% 吗？' if zh else 'Does the original weight still cancel 98%?',20,weight='bold')
    text(.06,.841,'后五段  ·  横条给出允许的法向权重 c，深色竖线是原值，白点是残差最小的位置。' if zh else 'Last five segments   /   Bars show allowed normal weights. The dark line is the original, dots mark optima.',11.5,slate)
    for i,j in enumerate([0,2]):
        y=.564-.373*i
        ax=fig.add_axes([.237,y,.69,.168])
        t=q[q.center==j];val=t.c0.iloc[0]
        text(.06,y+.18,['C128','N96'][i],16,weight='bold')
        text(.06,y+.119,('仍在区间内' if i==0 else '移出区间') if zh else ('Still inside' if i==0 else 'Falls outside'),11,teal if i==0 else orange,weight='bold')
        ax.set_ylim(-.55,1.75)
        ax.set_yticks([1,0],['Y','Y−10'],weight='bold')
        ax.set_xlim((.02375,.0265)if not i else (.00045,.000715))
        ax.set_xticks(([.024,.0245,.025,.0255,.026,.0265]if not i else [.00045,.0005,.00055,.0006,.00065,.0007]))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x,p:('%0.5f' if i else '%0.4f')%x))
        if not i:ax.xaxis.set_major_formatter(FuncFormatter(lambda x,p:'%0.4f'%x))
        ax.grid(axis='x',color=gray,lw=.85)
        for k,r in enumerate(t.sort_values('model').itertuples()):
            col=teal if k==0 else orange
            ax.barh([1-k],[r.upper-r.lower],left=r.lower,color=col,height=.46,zorder=3)
            ax.scatter(r.copt,1-k,s=68,c='white',edgecolor=ink,lw=1.4,zorder=5)
        ax.axvline(val,c=ink,lw=2.2,zorder=4)
        ax.text(val,1.85,('原值 ' if zh else 'Original ')+f'{val:.6f}',fontsize=11.5,ha='center',weight='bold')
    text(.06,.043,'复核后推导  /  C 来源、128k、Codex 数组。各行横轴不同。Y−10 额外移除指定 10∶2 项。' if zh else 'Post-seal calculation   /   C start, 128k, Codex arrays. Scales differ. Y−10 also removes the specified 10:2 term.',10,slate)
    output('weights')
    fig=plt.figure(figsize=(10.8,7.55))
    text(.06,.922,'谷底与两股响应等长的时刻' if zh else 'When the two lengths match and when the response bottoms out',17.6,weight='bold')
    text(.06,.868,'N96 的两个起点  /  每段 6,400 个样本。下图将各自最低样本对齐为第 0 天。' if zh else 'Two N96 starts   /   6,400 samples per segment. Day 0 below marks the lowest sample for each start.',11.2,slate)
    ax=fig.add_axes([.12,.538,.82,.27]);ax.grid(axis='y',color=gray)
    for j,col in [(2,teal),(3,orange)]:
        g=traces[j][0];idx=g.argmin()
        lab=('C' if j==2 else 'N')+(' 来源' if zh else ' start')
        ax.plot(epoch,g,lw=1,c=col,label=lab)
        ax.scatter(epoch[idx],g[idx],s=45,edgecolor='white',c=col,zorder=4)
        ax.annotate(f'{epoch[idx]:.7f}',(epoch[idx],g[idx]),xytext=(10,-2),textcoords='offset points',color=col,fontsize=11,weight='bold')
    ax.set_yscale('log');ax.set_ylim(.00013,.6);ax.set_xlim(1729,1731)
    ax.set_xticks(np.arange(1729,1731.1,.25));ax.xaxis.set_major_formatter(FuncFormatter(lambda v,p:('%0.2f'%v).rstrip('0').rstrip('.')))
    ax.set_ylabel('响应增益 G'if zh else 'Gain G');ax.legend(loc='lower right',frameon=False)
    ax.set_xlabel('段界时刻' if zh else 'Segment time')
    for i,j in enumerate([2,3]):
        g,dl,ang=traces[j];t=(epoch-epoch[g.argmin()])*H*365.25
        ax=fig.add_axes([.11+.465*i,.157,.372,.216])
        ax.grid(axis='y',color=gray);ax.axvline(0,c=gray,lw=1.4,zorder=0)
        k=np.flatnonzero((dl[1:]*dl[:-1])<0)[0]
        ax.axvspan(t[k],t[k+1],color=orange,alpha=.4,zorder=0)
        ax.plot(t,g*1000,c=ink,lw=2)
        ax.plot(t,abs(dl)*1000,c=orange,lw=1.6,ls='--')
        ax.plot(t,ang*1000,c=indigo,lw=1.35,ls=':')
        ax.set_xlim(-60,60);ax.set_xticks([-60,-30,0,30,60]);ax.set_ylim(0,3.5)
        ax.set_title((['C 来源  ·  相差不足一天','N 来源  ·  相差约 41 天']if zh else ['C start   /   Within a day','N start   /   About 41 days apart'])[i],color=ink,weight='bold',fontsize=12,loc='left',pad=8)
        if not i:ax.set_ylabel('增益 × 1000'if zh else 'Gain × 1000')
        ax.set_xlabel('距谷底的天数'if zh else 'Days from minimum')
    fig.legend(handles=[Line2D([0],[0],color=ink,lw=2),Line2D([0],[0],color=orange,ls='--',lw=2),Line2D([0],[0],color=indigo,ls=':',lw=2),Patch(fc=orange,alpha=.4)],labels=['净响应','长度差绝对值','夹角项平方根','等长夹区']if zh else ['Net response','Absolute length gap','Angular term (square root)','Equal-length bracket'],loc='lower center',ncol=4,frameon=False,fontsize=10.5,bbox_to_anchor=(.51,.003))
    output('valleys')
