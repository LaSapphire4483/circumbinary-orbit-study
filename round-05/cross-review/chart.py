import os
os.environ.setdefault('MPLCONFIGDIR','/tmp/r5review')
os.environ.setdefault('XDG_CACHE_HOME','/tmp/r5cache')
import pandas as pd,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
from pathlib import Path
ip=Path('inputs/round-05/neon/data')
df=pd.read_csv('outputs/phase_table.csv')
data=pd.read_csv(ip/'stageB_2d_precession_surface.csv')
data=data[(data.a_out==4.3)&(~data.has_outer)&(data.e_free>=.10)&(data.e_free<=.225)]
zhfont=Path('/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc')
ink='#142c46';blue='#245db0';teal='#008471';rust='#bd4a16';soft='#435970'
for lang in ['en','zh']:
    zh=lang=='zh'
    if zh and not zhfont.exists():continue
    def t(c,e):return c if zh else e
    plt.rcParams.update({'font.family':FontProperties(fname=zhfont).get_name() if zh else 'DejaVu Sans',
     'font.size':11,'axes.titlecolor':ink,'text.color':ink,'axes.labelcolor':soft,'xtick.color':soft,
     'ytick.color':soft,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#b7c2ce',
     'axes.unicode_minus':False,'legend.frameon':False})
    fig,(a,b)=plt.subplots(1,2,figsize=(13.1,5.9),gridspec_kw={'width_ratios':[1.12,1]})
    fig.subplots_adjust(left=.065,right=.97,top=.72,bottom=.195,wspace=.24)
    fig.text(.038,.907,t('4.3 AU   |   两个模型都命中 14 条，却漏掉不同的轨道','4.3 AU   |   Two models match 14 captures but miss different orbits'),size=18,weight='bold')
    fig.text(.04,.837,t('左图逐条对照终点偏心率。右图展示固定双星间距时的进动率，以及同一标定目标下找到的两条轨道。','Final eccentricity by phase (left) and precession at fixed binary separations, including two solutions for one target (right).'),size=11.4,color=soft)
    for ax in [a,b]:
        ax.grid(axis='y',color='#dce3ec',lw=.8);ax.set_axisbelow(True);ax.tick_params(length=3)
    a.set_title(t('A    漏判发生在哪些初相位？','A    Which phases were missed?'),loc='left',size=13,weight='bold',pad=12)
    for i in [0,1,2,8]:
        a.axvspan(i-.44,i+.44,color='#edf1f6',zorder=-1)
    for name,col,dx,mark,lab in [('M4',ink,0,'o',t('四体','Direct')),('M2',blue,-.2,'s',t('二维','2D')),('M3',rust,.2,'^',t('加修正','Adjusted'))]:
        a.scatter(df.phase_idx+dx,df[name],s=34,marker=mark,c=col,label=name+' '+lab,zorder=4)
    a.set(xlim=(-.7,15.7),ylim=(-.014,.30),xticks=np.arange(16),xlabel=t('初相位编号','Phase index'),ylabel=t('终点偏心率','Terminal eccentricity'))
    a.legend(loc='upper center',ncol=3,fontsize=10,columnspacing=1.1,handletextpad=.3,handlelength=1.3)
    a.text(4.2,.063,t('M2 漏掉 2、8 号','M2 misses 2 and 8'),color=blue,weight='bold')
    a.text(4.2,.119,t('M3 漏掉 0、1 号','M3 misses 0 and 1'),color=rust,weight='bold')
    b.set_title(t('B    同一短窗目标可以对应两种进动率','B    One short-window target, two rates'),loc='left',size=13,weight='bold',pad=12)
    for d,col in [(.099606,blue),(.09870,teal),(.09667,soft)]:
        pts=data[data.a_b==d]
        b.plot(pts.e_free,pts.w_4b,marker='o',ms=4.5,lw=1.9,color=col,label=f'{d:.6f} AU')
    q=pd.read_csv('followup/data/same_grid.csv').query('ias==True and e_target==.225').iloc[0]
    b.plot([.225,.225],[q.g,.747224],color=rust,lw=1.5,ls=':')
    b.scatter([.225],[q.g],color=rust,s=50,zorder=3)
    b.annotate('0.65692',(.225,q.g),xytext=(-6,-3),textcoords='offset points',color=rust,ha='right',weight='bold')
    b.annotate('0.74722',(.225,.747224),xytext=(-5,8),textcoords='offset points',color=blue,ha='right',weight='bold')
    b.set(xticks=np.arange(.10,.226,.025),xlim=(.096,.232),ylim=(.647,.779),ylabel=t('进动率（弧度 / 年）','Precession (rad/yr)'),xlabel=t('目标偏心率','Target eccentricity'))
    b.legend(ncol=3,loc='upper center',fontsize=9,columnspacing=.9,handlelength=1.3,handletextpad=.4)
    fig.text(.04,.05,t('右图的虚线连接两条轨道在同一间距 0.099606 AU 下的测量值。替换这个节点，M2 和 M3 的 16 条轨道结果均未改变。','Dotted line marks two starts at 0.099606 AU. Substituting the lower rate left all 16 M2 and M3 results unchanged.'),color=soft,fontsize=10.3)
    fig.savefig('outputs/comparison.'+lang+'.png',dpi=130,facecolor='white')
