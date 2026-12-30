from engine import *
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.ticker import ScalarFormatter
mpl.rcParams.update({'font.family':['DejaVu Sans','Noto Sans CJK JP'],'axes.unicode_minus':False,'font.size':11,
    'text.color':'#193B50','axes.labelcolor':'#183749','xtick.color':'#486071','ytick.color':'#486071',
    'axes.spines.right':False,'axes.spines.top':False,'axes.spines.bottom':False,'axes.spines.left':False})
profiles=read('supplement/profiles.csv');tr=read('troughs.csv')
teal,orange,purple,ink='#00746d','#b74c29','#775191','#183749'
def plain(ax):
    ax.tick_params(axis='both',which='both',length=0,pad=6)
    ax.grid(axis='y',which='major',color='#d7e3e5',zorder=0)
    ax.xaxis.set_major_formatter(ScalarFormatter(useOffset=False))
def line(x,y,s,fontsize=10,color=ink,**kw):
    fig.text(x,y,s,fontsize=fontsize,color=color,**kw)
def finish(stem):
    fig.savefig(f'figures/{stem}.{lang}.png',dpi=150,facecolor='white')
    plt.close(fig)
for lang in ['zh','en']:
    zh=lang=='zh'
    fig,axs=plt.subplots(2,1,figsize=(10.4,6.5));fig.subplots_adjust(left=.105,right=.945,top=.785,bottom=.175,hspace=.35)
    line(.046,.918,'两项响应接近反向时，长度仍决定抵消深度'if zh else'Alignment alone does not set the depth of cancellation',18,weight='bold')
    line(.046,.86,'C 来源  ·  每段 128,000 步  ·  ρ 越小，抵消越强。虚线标出预设的 2% 界限。'if zh else'C starts  ·  128,000 steps per segment  ·  Smaller ρ means deeper cancellation. Dashed line at 2%.',11)
    for axis,j in zip(axs,[0,2]):
        plain(axis)
        for model,color in [('Yminus10',orange),('Y',teal)]:
            z=profiles.query('center==@j and n==128000 and model==@model')
            axis.semilogy(z.edge,z.rho,c=color,lw=1.7,label='Y' if model=='Y'else'Y − 10')
        axis.axhline(.02,ls='--',c=ink,lw=1)
        axis.set_yticks([.0001,.001,.01,.1,1],['0.0001','0.001','0.01','0.1','1'])
        axis.set(xlim=(1720,1740),ylim=(.00002,1.45),ylabel='ρ',xticks=range(1720,1741,2))
        axis.text(.005,.94,seed(j),transform=axis.transAxes,weight='bold',va='top',bbox=dict(fc='white',ec='none',alpha=.85))
        axis.axvspan(1735,1740,color='#e9edf6',alpha=.60,zorder=-3)
        if not j:axis.legend(loc='upper right',ncol=2,frameon=False)
    line(.055,.055,'横轴为段界编号，每段显示 16 点。底色为后五段。Y − 10 在首段额外渐退指定的 10∶2 项。' if zh else'Edges shown at 16 samples per segment. Shading marks the final five segments. Y − 10 also tapers out 10∶2.',10)
    finish('geometry')
    fig,axs=plt.subplots(2,1,figsize=(10.4,6.7));fig.subplots_adjust(left=.094,right=.95,top=.795,bottom=.17,hspace=.31)
    line(.04,.924,'交接来源改变了局部低谷出现的位置'if zh else'The deepest sampled trough shifts with the starting state',18,weight='bold')
    line(.04,.866,'N96  ·  Y  ·  128,000 步  ·  每段 6,400 点  ·  原方向独立列'if zh else'N96  ·  Y  ·  128,000 steps  ·  6,400 samples per segment  ·  Independently evolved column',11)
    for axis,j in zip(axs,[2,3]):
        plain(axis)
        with np.load('raw/'+tags[j,128000,'Y']+'.npz')as z:
            g=norm(np.concatenate([z['samples'][8,-1:,5],z['extra'][:,: ,5].reshape(-1,4)])/units)
        t=1729+np.arange(len(g))/6400
        a=np.argmin(g)
        axis.semilogy(t,g,c=teal,lw=.8)
        axis.scatter(t[a],g[a],c=orange,zorder=4,s=35)
        axis.axvline(1730,c=purple,ls='--',lw=1)
        axis.scatter(1730,g[6400],c=purple,zorder=3,s=23)
        axis.text(.015,.09,('来源 'if zh else'Start ')+meta(j)['source'],va='bottom',weight='bold',transform=axis.transAxes)
        axis.annotate(f'{t[a]:.6f}    G = {g[a]:.6f}',xy=(t[a],g[a]),xytext=(t[a]+.12,.00042),color=orange,fontsize=10,arrowprops=dict(arrowstyle='-',color=orange))
        axis.set_yticks([.001,.01,.1,1],['0.001','0.01','0.1','1'])
        axis.set(xlim=(1729,1731),ylim=(.00015,1),ylabel='G',xticks=np.arange(1729,1731.01,.25))
    line(.05,.055,'橙点为采样最小值，紫点为第 1730 段界。曲线连接相邻采样点，未对谷底做插值。'if zh else'Orange marks each sampled minimum and purple marks edge 1730. No interpolation was used to locate the minima.',10)
    finish('troughs')
