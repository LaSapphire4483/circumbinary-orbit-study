from pathlib import Path
Path('figures').mkdir(exist_ok=True)
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
def graph(lang):
    zh=lang=='zh'
    plt.rcParams['font.family']=['Noto Sans CJK JP','DejaVu Sans']if zh else 'DejaVu Sans'
    plt.rcParams['axes.unicode_minus']=False
    def loc(a,b):return a if zh else b
    data=pd.read_csv('gains.csv')
    ink='#172f45';colors=['#00746d','#b34910']
    fig,ax=plt.subplots(1,2,figsize=(11.7,5.75),sharey=True)
    fig.subplots_adjust(left=.175,right=.966,top=.76,wspace=.10,bottom=.215)
    fig.text(.042,.905,loc('扰动长度相同，方向如何改变增益？','Equal offsets in different directions'),size=18,color=ink,weight='bold')
    fig.text(.042,.84,loc('第 1720 到 1740 段  ·  各点是不同起点来源、幅度和步数的末端增益','Endpoint gain from 1720 to 1740 across providers, amplitudes and resolutions'),size=11,color=ink)
    order=['direct','flat','flip','swap','swaprev','turn0','turn','normal']
    names=['实际方向','去法向','法向反号','交换斜率','交换并反号','旋转零斜率','旋转同斜率','法向']
    names=names if zh else order
    x=data[data.t==1740]
    lo=10.**np.floor(np.log10(x.G.min()));hi=10.**np.ceil(np.log10(x.G.max()))
    for a,model in zip(ax,['Y','Kepler']):
        a.set_xscale('log');a.set_xlim(lo,hi);a.set_ylim(7.6,-.6)
        a.set_title(loc('Y   保留 10∶2','Y   Retain 10∶2')if model=='Y'else loc('孤立二体参照','Isolated Kepler control'),fontsize=12,color=ink,loc='left',weight='bold')
        a.set_yticks(range(8),names)
        a.grid(axis='x',color='#d9e1e4',alpha=.85)
        a.set_axisbelow(True);a.spines[['top','right','left']].set_visible(False)
        a.tick_params(axis='both',which='both',length=0,pad=6,labelsize=10)
        a.axvline(1,color='#6c8295',ls=':',lw=1.1)
        for i,d in enumerate(order):
            for j,s in enumerate(['C128','N96']):
                y=i+(j-.5)*.32
                u=x[(x.model==model)&(x.seed==s)&(x.direction==d)]
                a.hlines(y,u.G.min(),u.G.max(),lw=2,color=colors[j])
                for v in u.itertuples():
                    a.scatter(v.G,y,marker='o'if v.eligible else 'x',s=22,color=colors[j])
    for i,label in enumerate(['C128','N96']):fig.text(.045+i*.083,.07,label,weight='bold',color=colors[i],size=11)
    fig.text(.24,.07,loc('横轴为对数刻度。圆点通过质量门槛，叉号表示未决。','Log scale. Circles meet the quality gates. Crosses are unresolved.'),color=ink,size=10)
    fig.savefig(Path('figures')/f'gain.{lang}.png',dpi=150)
    plt.close(fig)
for lang in ['zh','en']:graph(lang)
def curve(lang):
    zh=lang=='zh'
    plt.rcParams['font.family']=['Noto Sans CJK JP','DejaVu Sans']if zh else 'DejaVu Sans'
    def loc(x,y):return x if zh else y
    ink='#182e47'
    data=pd.read_csv('gains.csv')
    z=data[(data.t>0)&(data.model=='Y')]
    fig,panels=plt.subplots(1,2,figsize=(11.7,5.15))
    fig.subplots_adjust(left=.075,right=.96,bottom=.2,top=.715,wspace=.23)
    fig.text(.046,.905,loc('大部分放大在组合时相互抵消','Most of the two responses cancel in combination'),size=17,weight='bold',color=ink)
    cols=['#126a75','#bd4a15','#6e56ac']
    for i,(d,col)in enumerate(zip([loc('实际方向','Inherited'),loc('去掉法向','Tangent only'),loc('法向反号','Normal sign flipped')],cols)):
        fig.text(.047+.19*i,.817,d,color=col,weight='bold',fontsize=11)
    for ax,seed in zip(panels,['C128','N96']):
        ax.set_yscale('log')
        ax.set_xticks([1720,1725,1730,1735,1740]);ax.set_xlim(1719.7,1740.3)
        ax.set_title(seed,weight='bold',color=ink,loc='left',fontsize=12)
        ax.tick_params(axis='both',which='both',length=0,labelsize=9)
        ax.spines[['top','right','left']].set_visible(False)
        ax.grid(axis='y',color='#d4dde1');ax.set_axisbelow(True)
        for label,col in zip(['direct','flat','flip'],cols):
            a=z[(z.seed==seed)&(z.direction==label)]
            ok=a[a.eligible]
            h=ok.groupby('t').G.agg(['min','median','max']).reindex(range(1720,1741))
            ax.fill_between(h.index,h['min'],h['max'],color=col,alpha=.2)
            ax.plot(h.index,h['median'],marker='o',ms=3,lw=1.6,color=col)
            b=a[~a.eligible]
            if len(b):ax.scatter(b.t,b.G,s=23,color=col,marker='x',lw=.9)
    fig.text(.046,.05,loc('各段界的增益，对数刻度。线为合格格中位数，阴影为极差，叉号为未通过分辨门槛的读数。','Boundary gains on log scales. Lines and bands show eligible medians and ranges. Crosses mark unresolved cells.'),fontsize=10,color=ink)
    fig.savefig(Path('figures')/f'trace.{lang}.png',dpi=150);plt.close(fig)
for lang in ['zh','en']:curve(lang)
