"""Private comparison of two measured offsets, with explicitly labelled post-seal trial weights."""
from compare import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FormatStrFormatter
p=rd('posthoc_curves.csv');d=rd('posthoc_signs.csv')
g=rd('posthoc_order.csv').query('team=="N" and window=="late" and mode=="T"').set_index('id')
ink='#142C44';muted='#485D70';cyan='#007B79';coral='#BD4731';grey='#D9E3EA'
for lang in ('zh','en'):
    def t(a,b):return a if lang=='zh' else b
    plt.rcParams.update({'font.family':t('Noto Sans CJK JP','DejaVu Sans'),'font.size':11,'axes.unicode_minus':True,'axes.spines.top':False,'axes.spines.left':False,'axes.spines.bottom':False,'axes.spines.right':False})
    f=plt.figure(figsize=(12.4,6.5),dpi=148,facecolor='white')
    f.text(.053,.910,t('两道临界权重之间，增益可以降低，也可以升高','Between the two thresholds, gain can fall or rise'),fontsize=21,weight='bold',color=ink)
    f.text(.053,.849,t('C128 · N    /    后五段    /    移除指定 10∶2 项后的归一化增益差    /    采用搬运切向 t','C128 · N    /    Final five segments    /    Normalized gain change after 10∶2 removal    /    Transported tangent t'),fontsize=11.4,color=muted)
    for j,(key,color) in enumerate([('j1_m1',cyan),('j1_p1',coral)]):
        left=.073+.482*j;ax=f.add_axes([left,.296,.398,.397])
        s=g.loc[key]
        curve=p[p.id==key];u=d[(d.id==key)&(d.tangent=='t')]
        ax.set_xlim(curve.s.min(),curve.s.max());ax.set_ylim(-.925,.705)
        ax.axvspan(s.s1,s.s2,color=color,alpha=.091,zorder=0)
        for b in [s.s1,s.s2]:ax.axvline(b,color=color,ls='--',lw=1.35,alpha=.9)
        ax.set_yticks([-.8,-.4,0,.4]);ax.yaxis.set_major_formatter(FormatStrFormatter('%.1f'))
        ax.set_xticks([1.036,1.041,1.046,1.051,1.056]if j==0 else [1.0225,1.0235,1.0245,1.0250])
        ax.tick_params(labelsize=10,pad=6,length=0,colors=muted)
        ax.grid(axis='y',color=grey,linewidth=.65)
        ax.axhline(0,color=muted,lw=1)
        ax.plot(curve.s,curve.C,c=color,lw=2.6)
        sub=curve.iloc[::24];ax.scatter(sub.s,sub.N,edgecolors=color,facecolors='white',s=18,linewidths=1.05,zorder=5)
        ax.scatter(u.s,u.D128,marker='D',facecolors=ink,s=55,edgecolors='white',lw=1,zorder=7)
        m=u[u.slot=='inside'].iloc[0]
        ax.annotate(f'{m.D128:+.3f}',(m.s,m.D128),ha='left' if j==0 else 'right',xytext=(7,-19) if j==0 else (-9,12),textcoords='offset points',color=ink,weight='bold',fontsize=12)
        f.text(left,.762,['−0.0025°','+0.0025°'][j]+t(['    区间内降低','    区间内升高'][j],['    Lower inside','    Higher inside'][j]),color=color,weight='bold',fontsize=15)
        f.text(left,.719,t('等增益边界  ','Equal-gain thresholds  ')+f'{s.s1:.6f}  /  {s.s2:.6f}',fontsize=10.5,color=muted)
        ax.set_xlabel(t('法向与切向的相对权重比  s','Relative normal-to-tangent weight  s'),color=muted,labelpad=6,fontsize=11)
    f.legend([Line2D([],[],lw=2,c=muted),Line2D([],[],lw=0,marker='o',markeredgecolor=muted,markerfacecolor='white'),Line2D([],[],lw=0,marker='D',c=ink)],[t('Codex 封存矩阵','Codex matrix'),t('Neon 封存矩阵','Neon matrix'),t('封存后直接积分','Direct integration after sealing')],loc='lower center',bbox_to_anchor=(.5,.090),frameon=False,ncol=3,labelcolor=ink)
    f.text(.5,.051,t('两图的横轴范围不同。阴影区位于两根之间。菱形表示补算的试验权重，未计入盲测。','The horizontal scales differ. Shading marks the interval between roots. Diamonds are extra tests excluded from forecast scores.'),ha='center',fontsize=10,color=muted)
    f.savefig(f'gain.{lang}.png')
    plt.close(f)
