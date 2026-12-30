from compare import *
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch
from matplotlib.ticker import FuncFormatter
ink='#11354a';teal='#00776f';coral='#be4a2c';slate='#486071';grid='#dae4e7';violet='#725698'
mpl.rcParams.update({'font.family':['DejaVu Sans','Noto Sans CJK JP'],'text.color':ink,'axes.labelcolor':ink,'xtick.color':slate,'ytick.color':slate,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False,'font.size':11,'axes.unicode_minus':False})
def txt(x,y,v,fs=12,color=ink,**kw):fig.text(x,y,v,fontsize=fs,color=color,**kw)
def save(stem):
    fig.savefig('figures/'+stem+'.'+lang+'.png',dpi=160,facecolor='white');plt.close(fig)
a=tab('response');s=tab('superposition');z=tab('ratios')
for lang in ('zh','en'):
    zh=lang=='zh'
    fig=plt.figure(figsize=(10,5.65))
    txt(.053,.90,'两股近乎相反的响应，留下很小的净变化' if zh else 'Two large responses almost cancel',19,weight='bold')
    txt(.053,.836,'Neon  ·  C128 历史  ·  C 来源  ·  每段 128,000 步  ·  初始微扰 10⁻⁸  ·  第 1740 段界' if zh else 'Neon  ·  C128 history  ·  C start  ·  128,000 steps per segment  ·  offset 10⁻⁸  ·  edge 1740',11,slate)
    sub=s.query('team=="N" and t==1740 and center==0 and n==128000 and power==8').set_index('direction')
    r=sub.loc['direct'];u=sub.loc['flip'];h=sub.loc['turn']
    ax=fig.add_axes([.061,.21,.88,.58]);ax.set_xlim(-43,1930);ax.set_ylim(-.45,3.1);ax.axis('off')
    def arrow(x,y,X,c):
        ax.add_patch(FancyArrowPatch((x,y),(X,y),shrinkA=0,shrinkB=0,arrowstyle='-|>',mutation_scale=17,color=c,lw=2.9,capstyle='round'))
    for i,(label,rr) in enumerate(zip(['原方向','法向反号','切向旋转'] if zh else ['Original','Flip normal','Rotate tangent'],[r,u,h])):
        y=2.38-1.1*i
        ax.text(-25,y+.38,label,fontsize=12,ha='left',va='center',weight='bold')
        arrow(0,y,rr['T'],teal)
        x2=rr['T']+rr['N']*(-1 if i==0 else 1)
        arrow(rr['T'],y-.205,x2,coral)
        ax.plot([rr['T'],rr['T']],[y,y-.205],lw=1,ls=':',color=slate)
        ax.text(405,y+.36,f"{rr['T']:.2f}  {'−' if not i else '+'}  {rr['N']:.2f}",va='center',fontsize=12,color=slate)
        ax.text(1605,y+.20,'实测增益 G'if zh else'Measured G',ha='left',va='center',fontsize=10,color=slate)
        ax.text(1605,y-.14,f'{rr.gain:,.2f}',ha='left',va='center',fontsize=16,weight='bold')
    txt(.053,.128,'切向响应' if zh else 'Tangent',11,teal,weight='bold')
    txt(.19,.128,'法向响应' if zh else 'Normal',11,coral,weight='bold')
    txt(.326,.128,'图示按分量长度绘制，方向取近似值。' if zh else 'Arrows show magnitudes with approximate orientations.',10,slate)
    txt(.053,.059,'实际夹角依次为 179.9995°、0.0005° 和 0.3530°。右列取自独立微扰轨道，计算使用四维向量。' if zh else 'Angles are 179.9995°, 0.0005° and 0.3530°. Measured gains use the full four-dimensional state.',10,slate)
    save('cancel')
    fig=plt.figure(figsize=(10,6))
    txt(.056,.912,'第 1730 段的微弱响应仍有分歧'if zh else 'The weak response at edge 1730 remains unresolved',18,weight='bold')
    txt(.056,.85,'N96 历史  ·  C 来源  ·  每段 128,000 步  ·  原方向  ·  初始微扰 10⁻⁷' if zh else 'N96 history  ·  C start  ·  128,000 steps per segment  ·  original direction  ·  offset 10⁻⁷',11,slate)
    ax=fig.add_axes([.105,.24,.838,.50])
    y=a.query('t>0 and center==2 and direction=="direct" and power==7 and n==128000')
    ax.set_yscale('log');ax.set_ylim(.00055,2.3);ax.set_xlim(1719.8,1740.2)
    ax.set_yticks([.001,.01,.1,1]);ax.yaxis.set_major_formatter(FuncFormatter(lambda v,_:str(v).rstrip('0').rstrip('.')))
    ax.tick_params(length=0,which='both',pad=7);ax.set_xticks(np.arange(1720,1741,2))
    ax.grid(axis='y',which='major',c=grid)
    ax.axvspan(1728.55,1732.45,color='#f9ecda',zorder=-2)
    for team,c,m in [('C',teal,'o'),('N',coral,'s')]:
        r=y[y.team==team].sort_values('t')
        ax.plot(r.t,r.G,color=c,marker=m,lw=2 if team=='C' else 1.65,markersize=6.7 if team=='C' else 3.2,ls='-'if team=='C' else '--',label='Codex'if team=='C'else 'Neon')
        rr=r[~r.eligible]
        ax.scatter(rr.t,rr.G,s=102,edgecolor=c,facecolor='white',lw=2,marker=m,zorder=6)
    ax.plot(r.t,r.actual_gain,c=violet,lw=1.7,ls=':',label='实际交接差的增益（Neon）' if zh else 'Gain of actual handoff difference (Neon)')
    ax.legend(ncol=3,loc='lower left',bbox_to_anchor=(-.02,1.005),fontsize=10,frameon=False,handlelength=3)
    ax.set_ylabel('增益 G（对数刻度）' if zh else 'Gain G (log scale)')
    ax.annotate('0.001990',xy=(1730,.00199),xytext=(1732.4,.0050),color=coral,fontsize=10,arrowprops=dict(arrowstyle='-',color=coral))
    ax.annotate('0.000936',xy=(1730,.000936),xytext=(1724.55,.00089),color=teal,fontsize=10,arrowprops=dict(arrowstyle='-',color=teal))
    txt(.056,.105,'横轴为段界编号。空心标记表示该中心与方向在两档幅度、两档步数的联合检查中未通过。'if zh else 'X axis shows segment edges. Open symbols flag a failed joint check over two offsets and two step counts.',10,slate)
    txt(.056,.05,'底色覆盖至少一方未通过的段界。紫线用两个不同交接状态直接续算，与等幅微扰的起点不同。'if zh else 'Shading marks a failure by either solver. The dotted curve uses the two actual, unequal handoff states.',10,slate)
    save('weak')
