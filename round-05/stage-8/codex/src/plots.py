"""Bilingual figures. Values in years. Missing events never imputed in figure one."""
from pathlib import Path
import numpy as np,pandas as pd
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt, font_manager as fm
from matplotlib.patches import FancyBboxPatch
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter
font='/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc'
if Path(font).exists():plt.rcParams['font.family']=fm.FontProperties(fname=font).get_name()
ink='#152f46';muted='#42617a';blue='#2656a1';green='#007462';sand='#b14914'
paper='#fcfdfc';line='#dfe7ec'
plt.rcParams.update({'axes.spines.top':False,'axes.spines.right':False,'axes.spines.bottom':False,
    'axes.spines.left':False,'font.size':11,'text.color':ink,'xtick.color':muted,'ytick.color':muted,
    'figure.facecolor':paper,'axes.facecolor':paper,'axes.unicode_minus':False})
D=Path('part2')
a=pd.read_csv(D/'pairs.csv').query("mode=='raw' and slot<=8")
p=pd.read_csv(D/'events.csv')
q=pd.read_csv(D/'interaction.csv').query("span==1500 and w11==0 and mode=='raw'")
for lang in ['zh','en']:
    def tr(zh,en):return zh if lang=='zh' else en
    fig=plt.figure(figsize=(11.7,6.1))
    fig.text(.045,.911,tr('保留多少 11∶2 引力，外角能多锁多久？','How much longer does the outer lock last?'),size=20,weight='bold')
    fig.text(.045,.846,tr('相对原引力的失锁时延，单位为年。每个初相各用两档步长。','Delay in years relative to unmodified gravity. Each phase uses two step sizes.'),size=12,color=muted)
    ax=fig.add_axes([.035,.196,.93,.613]);ax.axis('off');ax.set_xlim(-1.98,8.55);ax.set_ylim(-.59,6.65)
    ax.text(-1.81,6.06,tr('初相','Phase'),color=muted,ha='left',va='center')
    ax.text(-.95,6.06,tr('步数','Steps'),color=muted,ha='center',va='center')
    for j in range(9):
        ax.text(j,6.06,f'{j*12.5:g}%',ha='center',va='center',color=ink,weight='bold')
    for idx,ph in enumerate((1,6,9)):
        y=5-idx*2.18
        ax.text(-1.64,y-.475,str(ph),ha='center',va='center',fontsize=17,weight='bold')
        for i,n in enumerate([32000,64000]):
            yy=y-i*.95
            ax.text(-.95,yy,str(n//1000)+'k',ha='center',va='center',fontsize=11.5,color=muted)
            rows=a[(a.phase==ph)&(a.n==n)]
            for r in rows.itertuples():
                j=r.slot;v=r.years
                code={'lower':'>','upper':'<','unknown':'?','observed':''}[r.kind]
                text=code+(f'{v:+,.0f}' if abs(v)>=.5 else ('0' if np.isfinite(v) else ''))
                color,fc=('#eaf0f4',ink)
                if r.decision=='strong':color,fc=green,'white'
                elif v<0:color,fc='#f9e0d0','#893817'
                elif v>0:color,fc='#d9ede8','#134b43'
                if r.kind=='unknown':color,fc='#e2e6ea',muted
                ax.add_patch(FancyBboxPatch((j-.463,yy-.42),.926,.84,boxstyle='round,pad=0,rounding_size=.065',fc=color,ec='none'))
                ax.text(j,yy,text,ha='center',va='center',color=fc,size=11.4,weight='bold' if fc=='white' else 'normal')
                if not r.complete:ax.plot(j+.374,yy+.313,marker='s',color=fc,ms=3)
    fig.text(.046,.126,tr('列为 11∶2 的保留比例，0% 为去项，100% 为原引力。深绿代表至少延迟 1,500 年，橙色代表提前。','Columns show the fraction retained. Dark green means at least 1,500 years of delay. Orange means earlier loss.'),size=10.7,color=muted)
    fig.text(.046,.069,tr('> 表示下限，? 表示方向未知。小方点标出提前触发保护的轨迹。图中使用段界读数。','> marks a lower bound and ? an unknown direction. Small squares flag early guards. Segment-edge readings.'),size=10.7,color=muted)
    fig.savefig(D/f'strength.{lang}.png',dpi=165);plt.close()
    fig=plt.figure(figsize=(11.3,6.8))
    fig.text(.05,.916,tr('先去掉邻近项，11∶2 的作用还剩多少？','How much does removing 11∶2 add after a neighbour is gone?'),size=18.8,weight='bold')
    fig.text(.05,.855,tr('每行比较同一起点的额外锁定年数。连线从保留邻项指向去掉邻项。','Extra years of lock at matched starts. Lines connect the gain before and after removing the neighbour.'),color=muted,size=11)
    low=min(-250,min(q.alone)-200,min(q.conditional)-200);high=max(2700,max(q.alone)+240,max(q.conditional)+240)
    for ic,nb in enumerate([10,12]):
        ax=fig.add_axes([.15+.423*ic,.225,.367,.49]);d=q[q.neighbor==nb]
        ax.set_xlim(low,high);ax.set_ylim(-.6,5.7)
        ax.set_title(tr(f'邻项 {nb}∶2',f'Neighbour {nb}∶2'),weight='bold',color=ink,pad=10)
        ax.axvline(0,color='#91a0a9',lw=1.3);ax.grid(axis='x',color=line)
        ax.xaxis.set_major_locator(mpl.ticker.MaxNLocator(nbins=5,integer=True))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda v,pos:f'{v:,.0f}'))
        ax.tick_params(length=0,pad=7)
        labels=[]
        for i,r in enumerate(d.sort_values(['phase','n']).itertuples()):
            y=5-i
            if i%2==0 and i>0:ax.axhline(y+.5,color=line)
            ax.plot([r.alone,r.conditional],[y,y],color='#88a3b6',lw=2,zorder=2)
            ax.scatter(r.alone,y,s=70,c=blue,marker='o',zorder=4)
            ax.scatter(r.conditional,y,s=70,c=sand,marker='D',zorder=5)
            labels.append(tr(f'{r.phase} 号  ·  {r.n//1000}k',f'{r.phase}  ·  {r.n//1000}k'))
        ax.set_yticks(np.arange(5,-1,-1),labels if ic==0 else ['']*6)
    fig.legend(handles=[Line2D([0],[0],color=blue,marker='o',ls='',ms=8,label=tr('邻项保留时去掉 11∶2','Gain with neighbour present')),
                   Line2D([0],[0],color=sand,marker='D',ls='',ms=8,label=tr('邻项已去掉时再去 11∶2','Gain with neighbour absent'))],
                   loc='center',bbox_to_anchor=(.5,.137),frameon=False,ncol=2)
    fig.text(.05,.04,tr('按共同有效终点截断。两条轨迹都锁到终点时，图上新增 0 年，真实时延仍未知。','Times are capped at the common endpoint. Two surviving locks yield zero added years here. Actual delay remains unknown.'),size=10.6,color=muted)
    fig.savefig(D/f'competition.{lang}.png',dpi=165);plt.close()

# All four actual event times for the phase 9 half-strength comparison.
b=pd.read_csv(D/'interaction.csv')
tab=b[(b.phase==9)&(b['mode']=='raw')&(b.span==1500)&(b.neighbor==10)&(b.w11==.5)].copy().sort_values('n')
times=list(tab[['B','T','N','D']].values)
fine=Path('check/neighbor.csv')
if fine.exists():
    e=pd.read_csv(fine)
    times.append(e.raw.fillna(e.cut).values)
for lang in ['zh','en']:
    def tr(zh,en):return zh if lang=='zh' else en
    fig=plt.figure(figsize=(10.6,6.0))
    fig.text(.045,.904,tr('9 号初相，削弱一半 11∶2 项能多锁多久？','Phase 9 · How long does halving the 11∶2 term add?'),size=19,weight='bold')
    fig.text(.045,.84,tr('线段长度给出削弱一半产生的时延。箭头表示到模拟终点仍未失锁。','Line length gives the delay from halving the target term. An arrow means still locked at the cutoff.'),color=muted,size=11)
    a=np.array(times)
    ax=fig.add_axes([.229,.222,.69,.51])
    ax.set_xlim(np.floor((a.min()-90)/100)*100,np.ceil((a.max()+140)/100)*100)
    ax.set_ylim(-.65,2*len(times)-.35)
    ax.xaxis.set_major_locator(mpl.ticker.MaxNLocator(nbins=6,integer=True))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v,pos:f'{v:,.0f}'))
    ax.grid(axis='x',color=line);ax.set_yticks([])
    ax.tick_params(length=0,pad=7)
    yy=2*len(times)-1
    for j,r in enumerate(times):
        if j:ax.axhline(yy-2*j+.5,color=line)
        for u,(color,title) in enumerate([(blue,tr('保留 10∶2','10∶2 on')),(green,tr('去掉 10∶2','10∶2 off'))]):
            y=yy-j*2-u;x1,x2=r[u*2:u*2+2]
            ax.plot([x1,x2],[y,y],c=color,lw=3,solid_capstyle='round')
            ax.scatter([x1],[y],s=52,facecolors=paper,edgecolors=color,lw=2,zorder=5)
            bound=(j==2 and u==1 and not np.isfinite(e.raw.iloc[3]))
            ax.scatter([x2],[y],s=85 if bound else 56,marker='>' if bound else 'o',c=color,zorder=5)
            ax.text((x1+x2)/2,y+.018,('>' if bound else '')+f'{x2-x1:+,.0f}'+tr(' 年',' yr'),ha='center',va='center',size=11,color=color,backgroundcolor=paper,weight='bold')
            ax.text(-.03,y,title,transform=ax.get_yaxis_transform(),ha='right',va='center',size=11,color=color)
        ax.text(-.183,yy-j*2-.5,str(32*2**j)+'k',transform=ax.get_yaxis_transform(),ha='right',va='center',weight='bold')
    ax.text(-.18,1.07,tr('每段步数','Steps'),transform=ax.transAxes,ha='right',size=10.4,color=muted)
    ax.set_xlabel(tr('失锁年份（模拟年）','Year of lock loss in the model'),color=muted,labelpad=9)
    fig.text(.046,.039,tr('空心点为完整 11∶2，实心点为保留一半。128k 是看到主试验结果后增加的检验。','Open dots show full 11∶2 strength and filled dots half strength. The 128k run is a post-hoc check.'),size=10.4,color=muted)
    fig.savefig(D/f'half.{lang}.png',dpi=170);plt.close()
