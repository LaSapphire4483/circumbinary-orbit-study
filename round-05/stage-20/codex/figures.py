from valleys import *
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.ticker import PercentFormatter
mpl.rcParams.update({'font.family':['DejaVu Sans','Noto Sans CJK JP'],'axes.unicode_minus':False,'font.size':11.4,
    'text.color':'#19384d','axes.labelcolor':'#173749','xtick.color':'#486071','ytick.color':'#486071',
    'axes.spines.right':False,'axes.spines.top':False,'axes.spines.bottom':False,'axes.spines.left':False})
ink,teal,red,gray='#153852','#007169','#b44726','#6d8497'
n=128000
t=read('timing.csv');r=t[(t.center==3)&(t.rate==n)].iloc[0]
h=days/n
a=np.load('raw/pair_3_128000.npz')['native'][:n*6//100+1]
g,d,l,q=measures(a);zero=(r.left+r.right)*.5
dt=(np.arange(len(a))+n*23//100-round((r.left-1729)*n)-.5)*h
take=(dt>=-7)&(dt<=49)
where=lambda b: int(round((b-1729)*n))-n*23//100
u,k,v=map(where,[r.nearest,r.time_peak,r.time])
G=read('geometry.csv')
def styl(ax):
    ax.tick_params(length=0,pad=7);ax.grid(axis='y',color='#dce5e8',lw=.8,zorder=0);ax.set_axisbelow(True)
def header(fig,title,sub):
    fig.text(.067,.937,title,fontsize=17.5,weight='bold',ha='left')
    fig.text(.067,.888,sub,fontsize=11.6,color='#425e6d',ha='left')
def finish(fig,name):
    fig.savefig(f'figures/{name}.{lang}.png',dpi=164,facecolor='white')
    plt.close(fig)
for lang in ['zh','en']:
    zh=lang=='zh'
    def loc(a,b):return a if zh else b
    fig,(ax,bx)=plt.subplots(2,1,figsize=(10.8,7.7),gridspec_kw={'height_ratios':[1.15,1]})
    fig.subplots_adjust(left=.124,right=.954,top=.81,bottom=.112,hspace=.35)
    header(fig,loc('净响应在第二个谷底更低','The deeper minimum lies in the second trough'),
       loc('N96 · N 起点    /    Y    /    每段 128,000 步    /    零日取等长夹区中点','N96 · N start    /    Y    /    128,000 steps per segment    /    Day 0 is the bracket midpoint'))
    for x in [ax,bx]:
        styl(x);x.set_xlim(-7,49);x.set_xticks(np.arange(0,50,10))
        for w in (0,dt[v]):x.axvline(w,color=gray,lw=1.1,ls=(0,(3,3)))
    ax.plot(dt[take],1.e3*g[take],color=ink,lw=2.45)
    ax.set_ylabel(loc('增益 G × 1000','Gain G × 1000'));ax.set_ylim(.05,1.55)
    ax.set_yticks([.3,.6,.9,1.2,1.5])
    for a1,s,off,col in zip([u,k,v],[loc('最近谷','Near equality'),loc('中间峰','Peak'),loc('主谷','Minimum')],[(16,-14),(0,12),(-18,-14)],[red,ink,teal]):
        ax.scatter([dt[a1]],[g[a1]*1.e3],s=65,c=col,edgecolor='white',zorder=5)
        ax.annotate(s+'  '+format(g[a1]*1e3,'.3f'),(dt[a1],g[a1]*1e3),xytext=off,textcoords='offset points',ha='center' if a1==k else ('left'if a1==u else 'right'),color=col,weight='bold',fontsize=10.5)
    ax.annotate('',(dt[v],.69),(0,.69),arrowprops=dict(arrowstyle='<->',color=teal,lw=1.4))
    ax.text(dt[v]/2,.73,loc('约 41.4 天','≈ 41.4 days'),ha='center',va='bottom',color=teal,bbox=dict(facecolor='white',edgecolor='none',pad=1))
    bx.plot(dt[take],np.sqrt(l[take])*1.e3,lw=2.3,c=red,label=loc('长度差 |d|','Length mismatch |d|'))
    bx.plot(dt[take],np.sqrt(q[take])*1.e3,lw=2.3,c=teal,label=loc('方向项 √Q','Orientation term √Q'))
    bx.set_ylim(-.03,1.33);bx.set_yticks([0,.3,.6,.9,1.2])
    bx.set_xlabel(loc('距等长夹区中点的天数','Days from the equal-length bracket midpoint'),labelpad=8)
    bx.set_ylabel(loc('分量 × 1000','Component × 1000'))
    bx.legend(loc='lower center',bbox_to_anchor=(.5,1.00),ncol=2,frameon=False)
    finish(fig,'lag')
    fig,axes=plt.subplots(1,2,figsize=(10.8,6))
    fig.subplots_adjust(left=.101,right=.949,top=.76,bottom=.196,wspace=.30)
    header(fig,loc('同样移除一半，两个历史的响应不同','The two histories respond differently at half strength'),
        loc('后五段    /    每段 128,000 步    /    纵轴为净响应占比，越低抵消越强','Last five segments    /    128,000 steps per segment    /    Smaller residuals mean stronger cancellation'))
    for j,ax in enumerate(axes):
        styl(ax);ax.axhspan(0,2,color='#e3f3eb');ax.axhline(2,color=teal,ls='--',lw=1.2)
        ax.set_title(['C128','N96'][j],weight='bold',loc='left',pad=12)
        for c0,col,dx,label in [(j*2,ink,-.17,'C'),(j*2+1,red,.17,'N')]:
            filt=G[(G.n==n)&(G.center==c0)&(G.window=='late')].set_index('model')
            vals=filt.loc[['Y','Half','Yminus10'],'rho'].values*100
            pieces=ax.bar(np.arange(3)+dx,vals,width=.31,color=col,label=label+loc(' 起点',' start'))
            ax.bar_label(pieces,fmt='%.2f',padding=(18 if j==0 else 4),fontsize=9.6,color=col)
        ax.set_xticks(range(3),['0','0.5','1']);ax.set_ylim(0,15);ax.set_yticks([0,2,5,10,15])
        ax.yaxis.set_major_formatter(PercentFormatter(100,decimals=0));ax.set_xlim(-.53,2.53)
        ax.set_xlabel(loc('移除比例 λ','Fraction removed λ'),labelpad=8)
    axes[0].set_ylabel(loc('剩余比例 ρ','Residual fraction ρ'))
    axes[0].legend(loc='upper left',frameon=False)
    fig.text(.5,.043,loc('浅绿带表示抵消达到 98% 的范围。柱顶数字为百分数。','Pale green marks at least 98% cancellation. Bar labels are percentages.'),ha='center',fontsize=10.5)
    finish(fig,'strength')
