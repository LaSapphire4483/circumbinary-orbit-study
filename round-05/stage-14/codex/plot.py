"""Bilingual view of the factorial design. No interpolation of first-passage times."""
import numpy as np,pandas as pd
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt,font_manager as fm
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator

font=fm.FontProperties(fname='/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc').get_name()
mpl.rcParams.update({'font.family':[font,'DejaVu Sans'],'axes.unicode_minus':False,'font.size':11,'figure.dpi':140})
e=pd.read_csv('events.csv').set_index(['arm','n'])
effects=pd.read_csv('effects.csv')
angles=pd.read_csv('angular.csv')
arms=['full','drop10','drop11','both'];ns=[96000,128000]
tints=['#264560','#087e73','#a94b22','#7751a2']
dark='#163449';grey='#617582';paper='#fbfaf6';grid='#dce3e5'
def style(ax):
    ax.set_facecolor(paper)
    for sp in ax.spines.values():sp.set_visible(False)
    ax.grid(True,axis='x',color=grid,linewidth=.8)
    ax.tick_params(axis='both',length=0,colors=grey,pad=6)
    ax.set_axisbelow(True)
    ax.xaxis.set_major_locator(MaxNLocator(7,integer=True))
def draw(lang):
    zh=lang=='zh'
    def t(a,b):return a if zh else b
    labels=(['原引力 F','仅去 10 X','仅去 11 Y','双移除 D'] if zh else ['Full F','Drop 10 X','Drop 11 Y','Drop both D'])
    f=plt.figure(figsize=(12,9.6),facecolor=paper)
    f.text(.06,.958,t('10∶2 与 11∶2 的四组对照','A four-arm test of 10:2 and 11:2'),fontsize=23,weight='bold',ha='left',color=dark)
    f.text(.06,.917,t('V1 初相 9    /    从第 1300 段界同步干预    /    每步末次更新使用补偿加法','V1 phase 9    /    Shared intervention from 1300    /    Compensated final updates'),ha='left',color=grey,fontsize=12)
    a=f.add_axes([.155,.592,.76,.205]);style(a)
    f.text(.06,.850,t('首次越线的段界与方向','First boundary and direction'),weight='bold',color=dark,fontsize=15)
    modes=[Line2D([0],[0],marker=m,ms=7,c=dark,linestyle='',label=g) for m,g in [('o','96k'),('s','128k')]]
    f.legend(handles=modes,loc='center right',bbox_to_anchor=(.935,.86),ncol=2,frameon=False,columnspacing=1,handletextpad=.2)
    pts=[]
    for i,arm in enumerate(arms):
        for j,n in enumerate(ns):
            r=e.loc[(arm,n)];v=r['T'];value=v if v>=0 else r.stop
            y=3-i+(.18 if j==0 else -.18)
            a.plot(value,y,marker=('o','s')[j] if v>=0 else '>',color=tints[i],ms=7)
            label=('+' if r.sign==1 else '−')+str(int(v)) if v>=0 else '>'+str(int(value))
            a.annotate(label,(value,y),xytext=(9,0),textcoords='offset points',va='center',fontsize=10,color=tints[i])
            pts.append(value)
    a.set_yticks(range(4),labels[::-1],color=dark)
    lo=min(pts);hi=max(pts);w=max(hi-lo,20)
    a.set_xlim(lo-.08*w,hi+.16*w);a.set_ylim(-.56,3.6)
    f.text(.06,.504,t('四个条件效应与交互量（段）','Conditional effects and interaction in segments'),fontsize=15,color=dark,weight='bold')
    ax=f.add_axes([.155,.213,.76,.245]);style(ax)
    ax.axvline(0,color=dark,linewidth=1)
    hints=[]
    for i,lab in enumerate(['X-F','D-Y','Y-F','D-X','I']):
        for j,n in enumerate(ns):
            r=effects[(effects.n==n)&(effects.effect==lab)&(effects.clock=='T')].iloc[0]
            v=r.segments;y=4-i+(.175 if j==0 else -.175)
            if not np.isfinite(v):
                if j==0:
                    ax.annotate(t('两组均未越线，顺序未知','Both censored, ordering unknown') if lab!='I' else t('缺少两个越线时间，符号未知','Two censored times, sign unknown'),(0,4-i),xytext=(9,0),textcoords='offset points',va='center',color=grey,fontsize=10)
                continue
            hints.append(v)
            col='#086e66' if v>0 else '#a94b22' if v<0 else grey
            ax.hlines(y,0,v,lw=2.2,color=col)
            marker=('o','s')[j] if r.relation=='=' else r.relation
            ax.plot(v,y,marker=marker,color=col,ms=6.6)
            ax.annotate(('' if r.relation=='=' else r.relation)+f'{v:+.0f}',(v,y),xytext=(9 if v>=0 else -9,0),
                        textcoords='offset points',ha='left' if v>=0 else 'right',va='center',color=col,fontsize=10)
    ax.set_yticks(range(5),['I','D − X','Y − F','D − Y','X − F'],color=dark)
    ax.set_ylim(-.6,4.6);lim=max(3,max(map(abs,hints),default=3));ax.set_xlim(-1.21*lim,1.21*lim)
    f.text(.155,.132,t('提前','Earlier'),color='#a94b22',ha='left')
    f.text(.915,.132,t('推迟','Later'),color='#086e66',ha='right')
    f.text(.06,.075,t('I = D − X − Y + F。每段约 15.50 年。上图正负号表示越线方向，下图正负号表示晚或早。','I = D − X − Y + F. Each segment spans 15.50 yr. Signs show direction above and timing shifts below.'),fontsize=11,color=dark)
    f.text(.06,.04,t('尖头与不等号表示单侧界限。外角越线本身无法判定共振捕获或行星逃逸。','An inequality marks a bound. An outer-angle crossing alone cannot diagnose capture or escape.'),fontsize=10,color=grey)
    f.savefig('figures/compare.'+lang+'.png',dpi=160)
    plt.close(f)
for lang in ['zh','en']:draw(lang)
pulse=pd.read_csv('pulse-traces.csv.gz')
def show_trace(lang):
    zh=lang=='zh'
    def t(x,y):return x if zh else y
    f=plt.figure(figsize=(12,9.6),facecolor=paper)
    f.text(.06,.946,t('段界之间发生了什么？','Between the recorded boundaries'),fontsize=22,color=dark,weight='bold')
    f.text(.06,.903,t('128k    /    上图取段界，下图取每段 64 个样本。点线只连接相邻样本。','128k    /    Boundaries above and 64 samples per segment below. Lines connect samples only.'),fontsize=12,color=grey)
    a=f.add_axes([.112,.535,.82,.248]);style(a)
    f.text(.06,.842,t('最早越线前的外角偏离（度）','Outer-angle offsets before the first crossing (degrees)'),weight='bold',fontsize=15,color=dark)
    a.axhline(0,lw=.9,color=grey);a.axhline(-180,lw=1.3,color='#a33c3c',ls='--')
    df=angles[(angles.n==128000)&angles.before_first]
    for i,arm in enumerate(arms):
        a.plot(df.edge,df[arm],color=tints[i],lw=1.35,label='FXYD'[i])
    a.set_xticks(range(1300,1384,10));a.set_xlim(1300,1384);a.set_yticks([-180,-120,-60,0,60]);a.set_ylim(-195,95);a.legend(ncol=4,frameon=False,loc='upper right',bbox_to_anchor=(1.02,1.255),handlelength=1.4,columnspacing=1)
    a.ticklabel_format(style='plain',useOffset=False)
    f.text(.06,.426,t('首次越线附近的短暂返回（度）','Brief returns near the first crossing (degrees)'),weight='bold',fontsize=15,color=dark)
    for i,(arm,start) in enumerate([('full',1383),('drop10',1422.375)]):
        b=f.add_axes([.11+i*.468,.171,.355,.175]);style(b)
        d=pulse[(pulse.arm==arm)&(pulse.n==128000)&pulse.coordinate.between(start,start+.875)]
        b.plot(d.coordinate,d.angle,lw=.91,color=tints[i],marker='o',ms=2.6)
        u=d[d.angle<-180]
        b.scatter(u.coordinate,u.angle,s=10,color='#b35432',zorder=5)
        b.axhline(-180,lw=1,color='#a33c3c',ls='--')
        b.ticklabel_format(style='plain',useOffset=False);b.set_xlim(start,start+.875)
        b.set_xticks(np.arange(np.ceil(4*start)/4,start+.876,.25));b.set_xlim(start-.055,start+.92);b.margins(y=.13)
        b.tick_params(labelsize=9)
        b.set_title([t('F   原引力','F   Full'),t('X   仅去 10','X   Drop 10')][i],loc='left',color=tints[i],fontsize=12,pad=10)
    f.text(.06,.086,t('横轴是段界坐标。红色虚线为 −180°，橙色点为负向越线样本。','Horizontal axes show segment coordinates. Orange samples lie below the dashed −180° line.'),fontsize=11,color=dark)
    f.text(.06,.044,t('段内样本仅用于追加检查。短暂返回的计数依赖采样密度，无法从这些点确定连续穿越次数。','Additional diagnostic only. Return counts depend on cadence. Continuous crossings remain unresolved.'),fontsize=10,color=grey)
    f.savefig('figures/trace.'+lang+'.png',dpi=160)
    plt.close(f)
for lang in ['zh','en']:show_trace(lang)
