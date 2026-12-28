"""Two independent views of the complete prespecified comparisons at both resolutions."""
import pandas as pd,numpy as np
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.ticker import FuncFormatter
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
figs=Path('figures');figs.mkdir(exist_ok=True)
E=pd.read_csv('edges.csv',float_precision='round_trip')
W=E.pivot(index='edge',columns='id',values='angle')
V=pd.read_csv('events.csv',float_precision='round_trip').set_index('id')
D=pd.read_csv('separation.csv.gz',float_precision='round_trip')
font=Path('/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc')
ink='#183958';muted='#496777';paper='#fdfdfb';line='#d9e5e6';sea='#087869';rust='#B74116';blue='#345DA0';orchid='#99508a'
mpl.rcParams.update({'font.family':FontProperties(fname=font).get_name() if font.exists() else 'DejaVu Sans','font.size':11.5,'text.color':ink,'axes.labelcolor':muted,'xtick.color':ink,'ytick.color':ink,'figure.facecolor':paper,'axes.facecolor':paper,'axes.spines.right':False,'axes.spines.top':False,'axes.spines.left':False,'axes.spines.bottom':False,'axes.grid':True,'grid.color':line,'axes.axisbelow':True,'grid.linewidth':.7,'axes.formatter.useoffset':False})
def say(zh,en):return zh if lang=='zh' else en
def setup(title,sub):
    fig,axes=plt.subplots(2,2,figsize=(12.4,8.6))
    fig.subplots_adjust(left=.09,right=.972,top=.774,bottom=.11,wspace=.23,hspace=.48)
    fig.text(.065,.932,title,fontsize=19,weight='bold')
    fig.text(.065,.88,sub,color=muted,fontsize=12)
    for ax in axes.flat:ax.tick_params(length=0,pad=6)
    return fig,axes
def legend(fig,items):
    fig.legend(handles=items,loc='lower center',bbox_to_anchor=(.51,.792),frameon=False,ncol=len(items),handlelength=2.5,columnspacing=2)
def finish(fig,k):
    fig.savefig(figs/f'{k}.{lang}.png',dpi=153);plt.close(fig)
palette=dict(CP=rust,CK=sea,NP=blue,NK=orchid)
for lang in ['zh','en']:
    fig,ax=setup(say('第 1301 段起点与后续加法对首次越线的影响','First crossing by incoming state and subsequent addition'),
           say('每幅图保持步数与续算加法不变。曲线连接段界采样点，水平虚线是负向阈值。','One step count and update rule per panel. Lines connect sampled edges. Dashes mark the negative threshold.'))
    legend(fig,[Line2D([0],[0],color=v,marker='o',label=k) for k,v in palette.items()])
    for i,n in enumerate([96000,128000]):
        for j,mode in enumerate(['P','K']):
            h=ax[i,j];h.set_title(f'{n//1000}k    /    '+(say('普通续算','Plain continuation') if j==0 else say('补偿续算','Compensated continuation')),loc='left',weight='bold',pad=9,fontsize=13)
            h.axhline(-180,color=ink,ls='--',lw=1.3)
            for k,(seed,col) in enumerate(palette.items()):
                key=f'{seed}_{mode}_{n}';s=W[key].loc[1420:1426]
                h.plot(s.index,s,color=col,lw=2.,ls=['-','--','-.',':'][k],marker=['o','s','^','D'][k],markersize=4.0,alpha=.95)
                evt=V.loc[key]
                txt=('+' if evt.sign>0 else '−')+str(int(evt['T'])) if evt['T']>=0 else '>'+str(int(evt.stop))
                h.text(.79,.9-k*.12,seed+'   '+txt,transform=h.transAxes,color=col,fontsize=10.8,weight='bold',backgroundcolor=paper)
            h.set_xlim(1419.8,1428.25);h.set_xticks(range(1420,1427));h.yaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x:.0f}°'.replace('-','−')))
            if i:h.set_xlabel(say('全局段界','Global edge'),labelpad=8)
            if not j:h.set_ylabel(say('外角偏离','Angle offset'),labelpad=7)
    finish(fig,'compare')
    fig,ax=setup(say('固定一种因素后，外角差怎样发展','Unwrapped angle gaps with one factor held fixed'),
           say('左列固定起点，只换后续加法。右列固定后续加法，只换两个普通加法起点。','Left, change the update on the same state. Right, change the plain seed and keep the same update.'))
    legend(fig,[Line2D([0],[0],color=rust,label=say('第一组','First pair')),Line2D([0],[0],color=blue,ls='--',label=say('第二组','Second pair')),Line2D([0],[0],color=ink,ls=':',label='1°  /  10°  /  90°')])
    for i,n in enumerate([96000,128000]):
        for j,comparisons in enumerate([[('CP_P','CP_K'),('NP_P','NP_K')],[('CP_P','NP_P'),('CP_K','NP_K')]]):
            h=ax[i,j];h.set_yscale('log');h.set_ylim(1e-13,1e5);h.set_yticks([1e-12,1e-9,1e-6,1e-3,1,1e3])
            h.set_yticklabels(['1e−12','1e−9','1e−6','1e−3','1','1,000'])
            h.set_xlim(1301,1500);h.set_xticks([1301,1350,1400,1450,1500])
            h.axvspan(1422,1425,color='#d1e7e3',zorder=0)
            h.set_title(f'{n//1000}k',loc='left',weight='bold',pad=10,fontsize=13)
            for x in (1,10,90):h.axhline(x,color=ink,lw=1,ls=':')
            for t,(a,b) in enumerate(comparisons):
                selected=D.loc[(D.left==f'{a}_{n}')&(D.right==f'{b}_{n}')]
                assert len(selected)>0
                h.plot(selected.edge,abs(selected.da).clip(lower=1e-13),color=[rust,blue][t],lw=1.7,ls=['-','--'][t])
                h.text(.18+.415*t,1.055,f'{a} / {b}',transform=h.transAxes,weight='bold',fontsize=10.6,color=[rust,blue][t])
            if not j:h.set_ylabel(say('外角差绝对值（度）','Absolute gap (deg)'),labelpad=4)
            if i:h.set_xlabel(say('全局段界','Global edge'),labelpad=8)
    finish(fig,'growth')
