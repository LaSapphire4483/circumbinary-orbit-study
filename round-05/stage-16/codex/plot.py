"""Figures from original tables. No trajectory updates."""
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import numpy as np,pandas as pd
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.ticker import MaxNLocator,FuncFormatter
from cadence import table as archive
from contrast import table
font=fm.FontProperties(fname='/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc').get_name()
ink='#132e43';blue='#185e95';sea='#00755e';muted='#43596c';red='#af4424';bg='#f9fbfa';gold='#a16a21'
plt.rcParams.update({'font.family':['DejaVu Sans',font],'font.size':11,'figure.facecolor':bg,'axes.facecolor':bg,
 'text.color':ink,'axes.labelcolor':ink,'axes.titleweight':'bold','axes.spines.top':False,'axes.spines.right':False,
 'axes.edgecolor':'#93a7b1','xtick.color':muted,'ytick.color':muted,'xtick.major.size':3,'ytick.major.size':3,
 'axes.axisbelow':True,'grid.color':'#dce3e5','grid.linewidth':.65,'axes.unicode_minus':False,'legend.frameon':False})
Path('figures').mkdir(exist_ok=True)
def finish(fig,name,lang):
    fig.savefig(f'figures/{name}.{lang}.png',dpi=166)
    plt.close(fig)
def offset(lang):
    zh=(lang=='zh');f,(a,b)=plt.subplots(1,2,figsize=(11.5,5),gridspec_kw={'width_ratios':[1.15,1]})
    f.subplots_adjust(left=.089,right=.95,bottom=.23,top=.71,wspace=.27)
    f.text(.052,.915,'A   /   X      ·      Neon 128k      ·      '+('实际速度角' if zh else 'Velocity clock'),color=sea,weight='bold')
    f.text(.052,.81,'五个连续步末回到界内，能否看到取决于采样时点' if zh else 'Five inside steps can disappear between samples',fontsize=18,weight='bold')
    r=archive('post-late.csv').query('team=="N" and n==128000 and obs=="velocity"')
    u=r.query('-7<=index<=7')
    a.axhline(0,c=ink,lw=.9);a.grid(axis='y')
    a.fill_between([-7.4,7.4],0,.05,color='#dcefe9')
    a.scatter(u['index'],u.margin,c=np.where(u.margin<0,blue,sea),s=30,zorder=3)
    v=u[u.seen32k];a.scatter(v['index'],v.margin,facecolors='none',edgecolors=red,s=120,zorder=4,lw=1.65)
    a.set(xlim=(-7.4,7.4),ylim=(u.margin.min()-.02,.06),xticks=range(-6,7,2))
    a.set_ylabel('距阈值余量 (°)' if zh else 'Margin inside threshold (°)')
    a.set_xlabel('相对步号，0 = 1423.1009375' if zh else 'Step relative to 1423.1009375')
    a.set_title('轮廓圈为原 32k 采样点' if zh else 'Rings mark the original 32k grid',loc='left',fontsize=11,pad=10)
    m=table('cadences').query('arm=="X" and team=="N" and n==128000 and obs=="velocity" and k>=8000')
    for i,row in enumerate(m.itertuples()):
        xx=np.arange(row.total)
        det=table('offsets').query('arm=="X" and team=="N" and n==128000 and obs=="velocity" and k==@row.k')
        assert len(det)==len(xx)
        b.scatter(xx,0*xx+i,c=np.where(det.hits>0,sea,'#cfd9dd'),s=73,marker='s')
        b.text(16,i,f'{row.detected}/{row.total}',va='center',ha='left',color=sea,weight='bold')
    b.set(xlim=(-.75,19.4),ylim=(2.55,-.6),yticks=[0,1,2],yticklabels=['8k','16k','32k'],xticks=range(0,16,3))
    b.set_xlabel('采样起点偏移（积分步）' if zh else 'Sampling offset in steps')
    b.set_title('绿色为能检出这次返回的偏移' if zh else 'Green offsets detect the visit',loc='left',fontsize=11,pad=10)
    f.text(.052,.045,'正余量表示界内。偏移计数基于同一条历史轨迹，不能当作独立样本。' if zh else 'Positive margin is inside. Offsets resample one archived trajectory and are statistically dependent.',color=muted,fontsize=10)
    finish(f,'sampling',lang)
def factorial(lang):
    zh=lang=='zh'
    f,axes=plt.subplots(2,2,figsize=(11.7,7.5),sharex=True)
    f.subplots_adjust(left=.086,right=.965,bottom=.144,top=.73,wspace=.20,hspace=.42)
    f.text(.045,.949,'B   /   DOP853     ·     '+('第 1500 至 1900 段界' if zh else 'Edges 1500–1900'),color=sea,weight='bold')
    f.text(.045,.876,'从同一起点换步长，和从不同起点用同一步长' if zh else 'One change at a time across the continuation',fontsize=18,weight='bold')
    f.text(.045,.807,'累计最大正则角差 (°)    /    细线为各自配对，深色线为两格同时改变' if zh else 'Running absolute peak (°)     /     Thin lines show single changes. Dark line changes both grids.',color=muted)
    src=table('factorial').query('obs=="canonical"')
    for i,arm in enumerate('YD'):
        for j,side in enumerate('CN'):
            a=axes[i,j];w=src.query('arm==@arm and producer==@side')
            for col,label,key,style in [(blue,'步长' if zh else 'Future grid','grid','solid'),(red,'起点' if zh else 'Start','seed','dashed')]:
                for steps in ['96','128']:
                    v=w[key+steps]
                    a.plot(w.t,abs(v).cummax(),lw=1.5,c=col,alpha=.87,ls=style,label=label if steps=='96' else None)
            a.plot(w.t,abs(w.diagonal).cummax(),c=ink,lw=2,label=('同时改变' if zh else 'Both'))
            a.grid(axis='y');a.set_xlim(1500,1900);a.set_ylim(bottom=0)
            a.set_xticks([1500,1600,1700,1800,1900])
            a.yaxis.set_major_locator(MaxNLocator(5))
            a.set_title(arm+'   /   '+('Codex' if side=='C' else 'Neon')+(' 提供起点' if zh else ' starts'),loc='left',fontsize=12)
            if i==1:a.set_xlabel('段界' if zh else 'Edge')
    f.legend(*axes[0,0].get_legend_handles_labels(),loc='lower center',bbox_to_anchor=(.5,.004),ncol=3)
    finish(f,'comparison',lang)
def gains(lang):
    zh=lang=='zh'
    f,axes=plt.subplots(1,2,figsize=(11.7,5.3))
    f.subplots_adjust(left=.087,right=.96,bottom=.24,top=.69,wspace=.24)
    f.text(.05,.935,'C   /   C128     ·     ε = 10⁻⁸, 10⁻⁷     ·     96k, 128k',weight='bold',color=sea)
    f.text(.05,.83,'短时间内，同等径向扰动会放大多少？' if zh else 'How much do matched radial perturbations grow?',weight='bold',fontsize=18)
    t=table('envelopes')
    for a,(di,title) in zip(axes,[('position','只改位置' if zh else 'Position only'),('momentum','只改动量' if zh else 'Momentum only')]):
        r=t.query('direction==@di');u=r.t.to_numpy()-1500
        for tag,color in [('Y',blue),('D',red)]:
            lo=r[tag+'_min'].to_numpy();hi=r[tag+'_max'].to_numpy()
            a.fill_between(u,lo,hi,color=color,alpha=.25)
            a.plot(u,np.sqrt(lo*hi),color=color,lw=1.5,marker='o',ms=3.4,label=tag)
        a.set_yscale('log');a.set_xticks([0,5,10,15,20]);a.grid(axis='y')
        a.set_ylabel('距离放大倍数' if zh else 'Distance gain')
        a.set_xlabel('交接后的段数' if zh else 'Segments after exchange')
        a.set_title(title,loc='left',pad=9,fontsize=12);a.legend(ncol=2,loc='lower right')
    f.text(.05,.055,'边界为四种条件下的最小和最大值，中线为几何中点。仅限 20 段，各组沿自己的初始径向。' if zh else 'Bands span four conditions. Lines are geometric midpoints. Each arm uses its own initial radial direction over 20 segments.',fontsize=10,color=muted)
    finish(f,'gains',lang)
if __name__=='__main__':
    import sys
    for lang in ['zh','en']:
        offset(lang)
        if 'prior' not in sys.argv:factorial(lang);gains(lang)
