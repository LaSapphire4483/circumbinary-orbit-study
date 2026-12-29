"""Plots from archived tables alone. Source contrasts use a single continuation solver."""
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt, ticker as ticks
import numpy as np,pandas as pd
from pathlib import Path
ink,muted,grid,paper='#132e42','#496374','#d7e3e4','#fffefb'
colors={'C128':'#006f84','N96':'#b44927'};other='#726287'
def init(language):
    global l, lang
    lang=language
    l=lambda z,e:z if lang=='zh' else e
    plt.rcParams.update({'font.family':l('Noto Sans CJK JP','DejaVu Sans'),'figure.facecolor':paper,'axes.facecolor':paper,
           'font.size':10,'axes.spines.left':False,'axes.spines.bottom':False,'axes.spines.top':False,'axes.spines.right':False,
           'text.color':ink,'axes.titlecolor':ink,'axes.labelcolor':muted,'xtick.color':muted,'ytick.color':muted,
           'xtick.major.size':0,'ytick.major.size':0,'axes.formatter.useoffset':False,'axes.unicode_minus':True})
def canvas(title,subtitle):
    f=plt.figure(figsize=(12,6))
    f.text(.055,.92,l('双星轨道研究     /     第五轮第十七阶段    ·    Codex 独立实验','CIRCUMBINARY ORBITS     /     ROUND 5   ·   STAGE 17     /     CODEX'),color=colors['C128'],weight='bold',size=10)
    f.text(.055,.834,title,size=18,weight='bold')
    f.text(.055,.77,subtitle,color=muted,size=10.5)
    return f
def axis(fig,box,title):
    a=fig.add_axes(box);a.grid(axis='y',color=grid,lw=.8);a.set_axisbelow(True)
    a.set_title(title,loc='left',pad=14,size=12,weight='bold');a.tick_params(pad=6)
    return a
def end(f,caption,file):
    f.text(.055,.047,caption,color=muted,size=10)
    f.savefig(f'figures/{file}.{lang}.png',dpi=175)
    plt.close(f)
def one():
    df=pd.read_csv('differences.csv');df=df[df.epoch==1720]
    f=canvas(l('从同一时刻接力，旧状态的细小差异延续到晚期','Small inherited differences persist into the late evolution'),
       l('第 1720 段交接   ·   Y 组   ·   每段 128,000 步   ·   两条支线都由 Codex 续算','Handoff at 1720   ·   Y   ·   128,000 steps per segment   ·   Codex continues both archived states'))
    a=axis(f,[.083,.22,.375,.445],l('两份交接状态的间距放大','Growth of the inherited separation'))
    b=axis(f,[.55,.22,.398,.445],l('两份交接状态的正则角差（度）','Canonical angle gap (degrees)'))
    for label,col in colors.items():
        v=df[(df.contrast=='source128')&(df.seed==label)]
        s=v[v.t<=1740];x=s.d/s.iloc[0].d
        a.plot(s.t,x,lw=2,c=col,marker='o',markersize=3,label=label)
        a.text(1740.4,x.iloc[-1],f'{x.iloc[-1]:.2f}×',color=col,weight='bold',va='center')
        b.plot(v.t,abs(v.can),lw=1.6,c=col)
        t=v.loc[v.can.abs().idxmax()]
        b.scatter(t.t,abs(t.can),c=col,zorder=4,s=19)
        b.annotate(f'{abs(t["can"]):.4g}°',xy=(t.t,abs(t['can'])),xytext=(-8,14) if label=='C128' else (-7,-15),textcoords='offset points',ha='right',color=col,weight='bold',bbox={'facecolor':paper,'edgecolor':'none','pad':0.5,'alpha':.95})
    a.set_yscale('log');a.set_xlim(1719,1744);a.set_xticks(np.arange(1720,1741,5));a.set_ylim(.02,120)
    a.axhline(1,ls='--',lw=.8,c=muted);a.legend(loc='upper left',frameon=False,ncol=2)
    b.set_yscale('log');b.set_ylim(1e-8,800);b.set_xlim(1717,1904);b.set_xticks([1720,1760,1800,1840,1880,1900])
    for u in [a,b]:
        u.set_xlabel(l('段界编号','Segment boundary'),labelpad=8);u.yaxis.set_minor_locator(ticks.NullLocator())
    end(f,l('左图以各自起始间距为 1。右图取同一时刻两条支线的角差绝对值，两图纵轴均为对数刻度。','Left panel uses each initial separation as one. The right panel shows absolute differences at matched times. Both panels use log scales.'),'restart')
if __name__=='__main__':
    for lang0 in ['zh','en']:
        init(lang0);one()
def two():
    df=pd.read_csv('gains.csv');y=df[(df.model=='Y')&(df.t==1740)]
    data=pd.read_csv('diag/end.csv')
    f=canvas(l('响应强弱取决于微扰方向','The observed direction can change the ordering'),
        l('第 1740 段   ·   左图为主实验   ·   右图比较 N96 原判和事后单独登记的直接检验','Boundary 1740   ·   Primary estimates on the left   ·   N96 with the separate post hoc test on the right'))
    a=axis(f,[.095,.235,.365,.44],l('四个方向的均方根放大 S','RMS gain S over directions'))
    b=axis(f,[.555,.235,.39,.44],l('沿 N96 旧差异方向的放大','Gain along the observed N96 direction'))
    for j,(seed,col) in enumerate(colors.items()):
        v=y[y.seed==seed].S
        a.bar([j],[v.mean()],width=.56,color=col)
        a.text(j,v.mean()+1400,f'{v.min():,.0f} – {v.max():,.0f}',ha='center',color=col,weight='bold',bbox={'facecolor':paper,'edgecolor':'none','pad':0.5,'alpha':.95})
    a.set_xlim(-.6,1.6);a.set_xticks([0,1],list(colors))
    a.set_ylim(0,45000);a.yaxis.set_major_formatter(ticks.StrMethodFormatter('{x:,.0f}'))
    z=data[data.seed=='N96'].sort_values(['source','n','eps'])
    b.axhspan(.60,.90,facecolor='#f7e4b9',alpha=.55);b.axhline(.75,lw=1.2,color='#886832',ls='--')
    xx=np.array([0,1,2,3,5,6,7,8])
    for col,label,v,off,mark in [(other,l('四列合成','Four columns'),z.axis_gain,-.08,'D'),(colors['N96'],l('直接微扰','Direct test'),z.gain,.08,'o')]:
        b.scatter(xx+off,v,color=col,label=label,s=32,marker=mark,zorder=4)
    b.set_xlim(-.7,8.7);b.set_ylim(.38,1.91);b.set_yticks([.5,.75,1,1.25,1.5,1.75]);b.set_xticks(xx,['−8','−7']*4)
    for j,k in zip([.5,2.5,5.5,7.5],['C · 96k','C · 128k','N · 96k','N · 128k']):
        b.text(j,-.19,k,ha='center',transform=b.get_xaxis_transform(),size=9)
    b.legend(loc='upper left',frameon=False,ncol=2,fontsize=9,handletextpad=.3)
    end(f,l('右图按起点提供方、步数和振幅指数排列。虚线约 0.75，色带为该值的 ±20%。判定仍以向量残差为准。','Right panel groups producer, step count and exponent. Band within 20% of 0.75. The formal check uses vector residuals.'),'directions')
if __name__=='__main__':
    for lang0 in ['zh','en']:
        init(lang0);two()
