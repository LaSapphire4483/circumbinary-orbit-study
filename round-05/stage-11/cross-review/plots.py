"""Review figures derived exclusively from local audited records."""
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.font_manager import FontProperties
from contrast import get
from matplotlib.ticker import MultipleLocator
fontfile='/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc'
family=FontProperties(fname=fontfile).get_name() if Path(fontfile).exists() else 'DejaVu Sans'
navy='#13324A';sea='#087568';blue='#365C99';rust='#BA461B';grey='#536D7C';grid='#DCE6E8';pale='#EBF5F3'
Path('figures').mkdir(exist_ok=True)
mpl.rcParams.update({'font.family':family,'font.size':12.2,'axes.edgecolor':grid,'text.color':navy,'axes.labelcolor':grey,'xtick.color':grey,'ytick.color':grey,'axes.spines.right':False,'axes.spines.top':False,'axes.spines.left':False,'xtick.major.size':0,'ytick.major.size':0,'axes.labelpad':6,'axes.titlesize':16,'axes.titleweight':'bold','figure.facecolor':'white','axes.facecolor':'white','axes.axisbelow':True,'axes.unicode_minus':True,'legend.frameon':False})
time=pd.read_csv('timing.csv')
shapes=pd.read_csv('shapes.csv').query('steps == 96000')
audit=pd.read_csv('audit.csv')
def state(a,c):
    return get(audit.loc[(audit.arm==a)&(audit.setting==c),'source'].item())['d']
def figtitle(fig,no,head,sub):
    fig.text(.03,.965,no,va='top',weight='bold',color=sea,fontsize=14)
    fig.text(.085,.971,head,va='top',weight='bold',fontsize=19)
    fig.text(.085,.915,sub,va='top',color=grey,fontsize=12)
def panel(ax,caption):
    ax.set_title(caption,loc='left',pad=11,fontsize=14)
    ax.grid(axis='y',color=grid,linewidth=.8)
def line(c,label,marker,**kw):return Line2D([],[],color=c,marker=marker,linestyle='none',markersize=8,label=label,**kw)
def save(fig,name,l):
    fig.savefig('figures/'+name+'.'+l+'.png',dpi=155)
    plt.close(fig)
for l in ['zh','en']:
    def t(zh,en):return zh if l=='zh' else en
    fig=plt.figure(figsize=(11,8.8))
    figtitle(fig,'01',t('同一条轨道，切换时刻只差 8.49 小时','Two switch times only 8.49 hours apart'),
        t('上图为 Neon 的 13 个扫描点和 4 个留出点。下图展示局部加密后找到的两个时刻。','Top panel shows 13 scan and 4 holdout times. The pair below comes from local refinement.'))
    ax=fig.add_axes([.127,.588,.824,.235])
    panel(ax,t('瞬间移除 10∶2 项后，首次越线与未越线的样本交替出现','After an abrupt switch, crossings alternate with non-crossings'))
    ax.axhspan(1475,1494,color=pale,zorder=0)
    ax.set_xlim(-18.25,18.25);ax.set_ylim(1364,1494);ax.set_yticks([1375,1400,1425,1450,1484],['1375','1400','1425','1450',t('未越线','No hit')])
    ax.set_xticks([-17,-12,-8,-4,0,4,8,12,17]);ax.set_xlabel(t('切换时刻相对第 1300.5 段的位置（天）','Switch time relative to 1300.5 (days)'))
    for r in time[time.arm.str.match('scan|hold')].itertuples():
        x=r.days_from_middle
        if r.repeat:
            y=r.N96
            ax.scatter([x],[y if y>0 else 1484],s=80,c=sea if y==-1 else blue,marker='o' if y==-1 else 'D',edgecolors='white',linewidth=1,zorder=4)
        else:
            ya,yb=(y if y>0 else 1484 for y in (r.N96,r.N128))
            ax.plot([x,x],[ya,yb],c=rust,lw=1.5,ls=':')
            ax.scatter([x,x],[ya,yb],s=65,marker='x',c=rust,linewidths=2.1,zorder=4)
    lg=[line(sea,t('到 1500 未越线','No crossing through 1500'),'o'),line(blue,t('首次越线段界','First crossing edge'),'D'),line(rust,t('两档步数给出不同读数','Grids disagree'),'x',markeredgewidth=2)]
    ax.legend(handles=lg,bbox_to_anchor=(.5,-.29),loc='upper center',ncol=3,fontsize=11.8,columnspacing=1.5,handletextpad=.45)
    ax=fig.add_axes([.127,.124,.824,.247])
    panel(ax,t('8.49 小时对照，两套程序给出同一个首次越线段界','The two codes agree on the first crossing for the later switch'))
    ax.axhline(-180,c=rust,ls='--',lw=1.6)
    ax.set_xlim(1374,1388.35);ax.set_ylim(-368,117);ax.set_yticks([-300,-180,-90,0,90])
    ax.set_xlabel(t('全局段界（每段约 15.50 年）','Global edge (15.50 years per segment)'))
    ax.set_ylabel(t('外角偏离（度）','Angle offset (°)'))
    for name,n,c,lab in [('left','bisect_m5025625',sea,t('早切换','Earlier')),('right','bisect_m5026250',blue,t('晚切换','Later'))]:
        xv=np.arange(1374,1389)
        y=state(n,'rk8_128k')[xv-1300]
        yy=get(f'extra/{name}_128000.npz')['d'][xv-1300]
        ax.plot(xv,y,lw=2.8,c=c,label=lab,zorder=2)
        ax.scatter(xv,yy,s=38,edgecolors=c,facecolors='white',linewidths=1.8,zorder=3)
    ax.legend(loc='lower left',ncol=2,fontsize=11)
    ax.annotate(t('第 1386 段首次越线','First crossing at 1386'),xy=(1386,-220.23),xytext=(1385,-265),ha='right',color=blue,fontsize=12,arrowprops=dict(arrowstyle='->',color=blue))
    ax.text(1374.15,-171,'−180°',color=rust,fontsize=11)
    fig.text(.127,.012,t('实线为 Neon，空心点为解封后的 Codex 复算，均为每段 128,000 步。连线仅用于阅读。','Lines show Neon and open circles the post-exchange Codex replay, both at 128k steps per segment.'),color=grey,fontsize=11)
    save(fig,'timing',l)
    fig=plt.figure(figsize=(11,8.4))
    figtitle(fig,'02',t('同样的中点和历时，渐退曲线仍会影响结果','The shape matters even at fixed midpoint and duration'),
        t('每行是一种渐退曲线。以未干预组第 1384 段为零点，负数表示更早越线。','Each row uses one profile. Negative values indicate earlier crossings than the control at edge 1384.'))
    ax=fig.add_axes([.185,.592,.755,.22])
    panel(ax,t('Codex 两档精度下的失锁时间变化（年）','Codex shifts in first crossing (years), identical on both grids'))
    ax.grid(False);ax.grid(axis='x',color=grid,lw=.9);ax.axvline(0,lw=1.6,c=navy)
    ax.set_yticks([2,1,0],['ε = −0.30',t('半余弦','Cosine'),'ε = +0.30'])
    ax.set_xlim(-128,417);ax.set_ylim(-.6,2.6);ax.set_xticks([-100,0,100,200,300,400])
    for y,r in zip([2,1,0],shapes.itertuples()):
        x1=r.delta_q*15.496846586151104;x2=r.delta_h*15.496846586151104
        ax.plot([x1,x2],[y,y],lw=3.8,c='#CCDCDD')
        for x,c,mark,sgn in [(x1,blue,'o',-1),(x2,sea,'D',1)]:
            ax.scatter(x,y,c=c,s=90,marker=mark,zorder=4)
            ax.text(x+sgn*12,y,('%+.1f'%x).replace('-','−'),va='center',ha='right' if sgn<0 else 'left',color=c,weight='bold',fontsize=11.8)
    ax.legend(handles=[line(blue,t('历时 3.87 年','3.87-year ramp'),'o'),line(sea,t('历时 7.75 年','7.75-year ramp'),'D')],loc='upper center',bbox_to_anchor=(.48,-.18),ncol=2)
    ax=fig.add_axes([.133,.128,.811,.26])
    panel(ax,t('仍有分歧的案例，历时 1.55 年的半余弦渐退','Unresolved case with a 1.55-year cosine ramp'))
    ax.axhline(-180,c=rust,ls='--',lw=1.5)
    ax.set_xlim(1384,1436);ax.set_ylim(-350,162);ax.set_yticks([-300,-180,-90,0,90])
    ax.set_ylabel(t('外角偏离（度）','Angle offset (°)'));ax.set_xlabel(t('全局段界','Global edge'))
    x=np.arange(1384,1437)
    for y,c,lab in [(state('ramp010_m050','rk8_160k'),blue,'Neon'),(get('reference/w10_160000.npz')['d'],sea,'Codex')]:
        ax.plot(x,y[x-1300],lw=2.5,c=c,label=lab)
    ax.legend(loc='lower left',ncol=2)
    ax.text(1384.5,-167,'−180°',c=rust,fontsize=11)
    ax.annotate(t('第 1423 段','Edge 1423'),xy=(1423,state('ramp010_m050','rk8_160k')[123]),xytext=(1417,-263),ha='right',color=blue,fontsize=12,arrowprops=dict(arrowstyle='->',color=blue))
    fig.text(.133,.015,t('下图均为每段 160,000 步。Codex 使用第十阶段复核存档。两组对照采用相同的越线判据。','Both lower curves use 160k steps per segment. The Codex run comes from the Stage 10 review.'),fontsize=11,color=grey)
    save(fig,'probes',l)
