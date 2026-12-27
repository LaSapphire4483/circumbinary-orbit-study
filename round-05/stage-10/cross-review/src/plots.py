from pathlib import Path
import numpy as np,pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.lines import Line2D
ttc='/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc'
ink='#143853';light='#547083';grid='#d8e4ec';green='#007969';blue='#225e9f';red='#c64821';amber='#be841a'
x=pd.read_csv('part2/events.csv')
v=pd.read_csv('part2/segments.csv.gz')
def prep(ax):
    ax.set_axisbelow(True)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,labelcolor=light,labelsize=10.5,pad=7)
def title(f,t,s):
    f.text(.047,.949,t,fontsize=18.5,weight='bold',color=ink,va='top')
    f.text(.047,.883,s,fontsize=11.2,color=light,va='top')
def get(name,n):
    return x[(x.arm==name)&(x.n==n)].iloc[0]
def signal(name,n):
    r=v[(v.arm==name)&(v.n==n)]
    return r.end.to_numpy(),r.angle.to_numpy()
for lang in ['zh','en']:
    tr=lambda z,e:z if lang=='zh' else e
    mpl.rcParams.update({'font.family':[fm.FontProperties(fname=ttc).get_name(),'DejaVu Sans'] if lang=='zh' else ['DejaVu Sans'],
                          'axes.unicode_minus':True,'text.color':ink})
    fig=plt.figure(figsize=(11.8,7.2))
    title(fig,tr('只改变 10∶2 的移除时刻与历时','Changing when and how long removal of 10∶2 takes'),
          tr('V1 · 9 号初相    从 1300 段界共同出发。两档步长的读数按每段 32,000 步和 64,000 步排列。',
             'V1 · Phase 9    Same initial state at 1300. Readings are ordered by 32,000 then 64,000 steps per segment.'))
    ax=fig.add_axes([.255,.165,.532,.606])
    prep(ax)
    ax.set_xlim(1367,1506);ax.set_ylim(-.55,9.6)
    ax.set_yticks([]);ax.set_xticks([1370,1400,1430,1460,1490])
    ax.xaxis.grid(True,color=grid,lw=.8)
    ax.axvline(1384,color=light,lw=1,ls='--')
    ax.axvline(1500,color=light,lw=.9)
    for u,lab in [(-.305,tr('中点','Midpoint')),(-.112,tr('历时','Duration')),(.48,tr('首次越线段界','First crossing edge')),(1.166,tr('32k  /  64k','32k  /  64k'))]:
        ax.text(u,1.028,lab,ha='center',fontsize=11,color=light,weight='bold',transform=ax.transAxes)
    arms=['base','step0','step25','ramp25','step50','ramp50','full','step75','ramp75','step100']
    for i,name in enumerate(arms):
        y=9-i
        isstep=name.startswith('step')
        base=name=='base'
        color=light if base else blue if isstep else red if name=='full' else green
        if y in [8,3,4,5,0]:
            ax.axhspan(y-.49,y+.49,color='#eff5f8',lw=0,zorder=-3)
        m='—' if base else '0.50' if name=='full' else '%.2f'%(int(name[4:])/100)
        typ=tr('基线','Baseline') if base else tr('瞬间','Step') if isstep else tr('一段','1 seg') if name=='full' else tr('半段','½ seg')
        for xx,lab in [(-.305,m),(-.112,typ)]:
            ax.text(xx,y,lab,ha='center',va='center',fontsize=11,weight='bold',color=color,transform=ax.get_yaxis_transform())
        vals=[]
        for n,dy,mk in [(32000,.105,'o'),(64000,-.105,'D')]:
            t=get(name,n)
            assert t.stop==1500
            val=int(t.raw)
            vals.append(str(val) if val>=0 else '—')
            if val<0:
                ax.annotate('',xy=(1501,y+dy),xytext=(1488,y+dy),arrowprops=dict(arrowstyle='->',lw=1.55,color=color))
            else:
                ax.scatter(val,y+dy,color=color,marker=mk,s=41,zorder=3,edgecolor='white',linewidth=.6)
        ax.text(1.166,y,'   /   '.join(vals),transform=ax.get_yaxis_transform(),ha='center',va='center',fontsize=10.5,color=color,weight='bold')
    fig.text(.047,.058,tr('中点以 1300 为零，单位为段。虚线为原引力组的 1384。箭头表示到 1500 仍未越线。',
          'Midpoint in segments after 1300. Dashed line marks baseline loss at 1384. Arrows indicate no crossing through 1500.'),color=light,fontsize=10.5)
    fig.savefig(f'part2/timing.{lang}.png',dpi=150)
    plt.close(fig)
    fig=plt.figure(figsize=(11.8,7.9))
    title(fig,tr('把移除中点固定在第 1300.5 段','Hold the removal midpoint at edge 1300.5'),
        tr('三种方案在第一段移除的系数积分相同。下图显示每段 64,000 步的外角，越线后只保留两个段界。',
           'Equal integrated coefficient removal over segment one. The lower plot ends each crossing trace two edges after loss.'))
    t=np.linspace(0,1,1601)
    ax=fig.add_axes([.108,.577,.823,.221]);prep(ax)
    ax.set_xlim(0,1);ax.set_ylim(-.08,1.08)
    ax.set_xticks([0,.25,.5,.75,1])
    ax.set_yticks([0,.5,1],labels=['0','50%','100%'])
    ax.grid(color=grid,linewidth=.7)
    ax.set_xlabel(tr('从第 1300 段界起经过的时间（段）','Time in segments after edge 1300'),labelpad=6,color=light)
    arms=[('step50',0,blue,tr('瞬间移除','Instantaneous')),('ramp50',.5,green,tr('半段渐退','Half-segment ramp')),('quarter',.25,red,tr('四分之一段渐退','Quarter-segment ramp'))]
    for a,w,c,lab in arms:
        if w:
            ax.plot(t,.5*(1-np.cos(np.pi*np.clip((t-.5)/w+.5,0.,1.))),color=c,lw=2.6,label=lab)
        else:
            ax.plot([0,.5,.5,1],[0,0,1,1],color=c,lw=2.1,label=lab)
    ax.legend(ncol=3,frameon=False,loc='lower center',bbox_to_anchor=(.5,1.002),fontsize=10.5)
    ax.set_ylabel(tr('已移除比例','Fraction removed'),color=light)
    ax=fig.add_axes([.108,.139,.823,.288]);prep(ax)
    ax.set_ylim(-310,242)
    for u in [-180,180]:ax.axhline(u,ls='--',color=light,lw=1)
    ax.axhspan(-180,180,color='#edf5f6',lw=0)
    ax.set_yticks([-180,0,180],labels=['−180°','0°','180°'])
    ax.set_xticks([1300,1325,1350,1375,1400,1425,1450,1475,1500])
    ax.set_xlim(1300,1500)
    ax.set_title(tr('外角偏移 · 每段 64,000 步','Outer angle offset · 64,000 steps per segment'),
                 fontsize=12,weight='bold',pad=9,loc='left')
    for a,w,c,lab in arms:
        E,Y=signal(a,64000)
        e=int(get(a,64000).raw)
        keep=E<=e+2 if e>=0 else E<=1500
        ax.plot(E[keep],Y[keep],lw=1.55,color=c)
        if e>=0:
            val=Y[np.where(E==e)[0][0]]
            ax.scatter(e,val,color=c,s=36,zorder=4)
            ax.annotate(str(e),(e,val),textcoords='offset points',xytext=(-10,-12),ha='right',weight='bold',fontsize=10,color=c)
        else:
            ax.text(1499,121,tr('截止未越线','No crossing by cutoff'),ha='right',fontsize=10.5,color=c,weight='bold')
    ax.set_xlabel(tr('段界编号','Edge index'),labelpad=7,color=light)
    fig.savefig(f'part2/traces.{lang}.png',dpi=150)
    plt.close(fig)
