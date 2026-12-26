from pathlib import Path
import numpy as np, pandas as pd
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt, font_manager as fm
from matplotlib.ticker import FuncFormatter
from matplotlib.lines import Line2D
font='/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc'
if Path(font).exists():plt.rcParams['font.family']=fm.FontProperties(fname=font).get_name()
ink='#162f45';muted='#496679';blue='#2e58a3';green='#00795e';sand='#b14914'
paper='#fcfdfc';line='#dfe7ec'
plt.rcParams.update({'axes.spines.top':False,'axes.spines.right':False,'axes.spines.bottom':False,
    'axes.spines.left':False,'font.size':11,'text.color':ink,'xtick.color':muted,'ytick.color':muted,
    'figure.facecolor':paper,'axes.facecolor':paper,'axes.unicode_minus':False})
H=23245.269879226656/1500
D=Path('../neon/data/p2_states')
p=np.load(D/'pre1230_own_p06.npz')['states']
tail=np.load(D/'late_own_p06_w0_tol13.npz')['states']
q=np.concatenate([p[:-1],tail])
def angle(q):
    center=(q[:,0]+q[:,1])*.5
    def orb(k,mu):
        x,y,u,v=(q[:,k]-center).T
        r=np.hypot(x,y);h=x*v-y*u
        z=v*h/mu-x/r+1j*(-u*h/mu-y/r)
        a=1/(2/r-(u*u+v*v)/mu);s=(x*u+y*v)/np.sqrt(mu*a)
        return np.angle(z),np.angle(z)+np.arctan2(s,1-r/a)-s
    t=np.arange(len(q))*H
    a=np.unwrap(2*(orb(3,4*np.pi**2)[0]-orb(2,4*np.pi**2*1.03)[1]))
    return np.degrees(a-np.median(a[(t>=6000)&(t<=12000)]))
index=np.arange(1451,1468);time=index*H
traces={'Neon':angle(q)[index]}
for l in [6,20]:
    st=np.load(f'orders/L{l}_256000.npz')['states']
    traces['L'+str(l)]=angle(np.concatenate([q[:1451],st]))[index]
pd.DataFrame(dict(edge=index,year=time,**traces)).to_csv('order_plot.csv',index=False)
nn=pd.read_csv('neon_pairs.csv');nn=nn[(nn.kind=='late')&(nn.arm=='w0')&nn.source.str.startswith('own')&(nn.phase!=7)]
cc=pd.read_csv('codex_pairs.csv').query("arm=='off'")
ph=pd.read_csv('phase_comparison.csv')
for lang in ['zh','en']:
    def tr(zh,en):return zh if lang=='zh' else en
    fig=plt.figure(figsize=(10.4,5.65))
    fig.text(.05,.90,tr('6 号初相为何相差 62 年？','Why do the phase 6 times differ by 62 years?'),size=20,weight='bold')
    fig.text(.05,.836,tr('同一段界起点，固定每段 256,000 步。只改变去项公式保留到哪一阶。','Same restart and 256,000 steps per segment. Only the spatial truncation changes.'),size=11.5,color=muted)
    ax=fig.add_axes([.10,.17,.85,.542])
    ax.set_xlim(1450.9,1464.7);ax.set_ylim(-70,350);ax.set_xticks([1451,1453,1455,1457,1459,1461,1463])
    ax.set_yticks([0,90,180,270]);ax.tick_params(length=0,pad=7);ax.grid(axis='y',color=line)
    ax.axhline(180,color=muted,lw=1.2,linestyle=(0,(3,3)))
    ax.text(1451.1,195,tr('失锁判据  +180°','Loss threshold  +180°'),color=muted,fontsize=10)
    for k,color,label in [('L6',blue,tr('保留到 6 阶','To order 6')),('L20',sand,tr('保留到 20 阶','To order 20'))]:
        ax.plot(index,traces[k],color=color,lw=2.5,marker='o',ms=4,label=label)
    ax.scatter(index,traces['Neon'],s=60,facecolors='none',edgecolors=ink,zorder=5,lw=1.3,label=tr('Neon 段界','Neon samples'))
    for k,edge,color,txt,xy in [('L20',1459,sand,'22,609.90',(1456.1,273)),('L6',1463,blue,'22,671.89',(1461.2,62))]:
        theta=traces[k][edge-1451]
        ax.plot(edge,theta,marker='o',ms=9,color=color,zorder=6)
        ax.annotate(txt+tr(' 年',' yr'),(edge,theta),xytext=xy,color=color,weight='bold',size=12,
                    arrowprops={'arrowstyle':'->','color':color,'lw':1.2,'shrinkB':8})
    ax.legend(loc='lower center',bbox_to_anchor=(.5,1.01),frameon=False,ncol=3,fontsize=11)
    ax.set_xlabel(tr('段界编号   ·   每段约 15.50 年','Segment edge   ·   15.50 years per segment'),labelpad=11,color=muted)
    ax.set_ylabel(tr('外角相对偏移（度）','Angle offset (degrees)'),labelpad=8,color=muted)
    fig.savefig('order.'+lang+'.png',dpi=170);plt.close()
    fig=plt.figure(figsize=(10.4,8.3))
    fig.text(.05,.933,tr('哪些初相的延迟至少有 1,500 年？','Which phases show at least 1,500 years of delay?'),size=18,weight='bold')
    fig.text(.05,.886,tr('每行取各组最保守的结果。若任一配对到终点仍双双锁定，用问号标示。','Each group shows its weakest repeat. A question mark flags an unresolved pair.'),size=11,color=muted)
    ax=fig.add_axes([.12,.16,.80,.65])
    ax.set_xlim(0,2780);ax.set_ylim(-.6,14.6);ax.set_yticks(np.arange(15),ph.phase.iloc[::-1]);ax.set_xticks(np.arange(0,2501,500))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x:,.0f}'))
    ax.grid(axis='x',color=line);ax.tick_params(length=0,pad=7)
    ax.axvline(1500,color=muted,lw=1.35,ls='--')
    for i,row in ph.iterrows():
        y=14-i
        if row.both:ax.axhspan(y-.45,y+.45,facecolor='#e8f4ed',lw=0,zorder=-1)
        for data,offs,col in [(nn,.16,green),(cc,-.16,blue)]:
            s=data[data.phase==row.phase]
            if any(s.typ=='unknown'):
                ax.text(85,y+offs,'?',fontsize=13,color=col,va='center',ha='center',weight='bold')
            else:
                w=s.loc[s.years.idxmin()]
                ax.plot([0,w.years],[y+offs]*2,color=col,alpha=.64,lw=2.1)
                ax.scatter(w.years,y+offs,s=48,c=col,marker='>' if w.typ=='lower' else 'o',zorder=3)
    labs=[Line2D([0],[0],color=col,lw=3,label=k) for k,col in [('Neon',green),('Codex',blue)]]
    labs+=[Line2D([0],[0],color=ink,linestyle='none',marker=k,ms=7,label=v) for k,v in [('>',tr('下限','Lower bound')),('o',tr('已测时延','Measured delay'))]]
    ax.legend(handles=labs,loc='lower center',bbox_to_anchor=(.5,1.01),frameon=False,ncol=4,fontsize=11)
    ax.set_xlabel(tr('去项后额外维持同步的时间（年）','Extra years of locking after removal'),labelpad=12,color=muted)
    ax.set_ylabel(tr('初相编号','Phase'),labelpad=12,color=muted)
    fig.text(.05,.038,tr('浅绿标出双方所有重复都超过 1,500 年的 8 个初相。7 号仅用于校准。','Green rows mark 8 phases clearing 1,500 years in all repeats on both sides. Phase 7 is for calibration.'),size=10.5,color=muted)
    fig.savefig('phase.'+lang+'.png',dpi=160);plt.close()
