"""Graphics drawn only from the private post-seal measurements."""
import numpy as np,pandas as pd,matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt,font_manager as fm
import sys
from pathlib import Path
font=fm.FontProperties(fname='/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc').get_name()
ink='#112c45';blue='#245e9c';amber='#bc481d';green='#007662';grey='#415e72';faint='#d6e1e7';paper='#fafcfc'
plt.rcParams.update({'font.family':['DejaVu Sans',font],'font.size':11,'figure.facecolor':paper,
 'axes.facecolor':paper,'text.color':ink,'axes.labelcolor':ink,'axes.titleweight':'bold',
 'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#a2b0bc','xtick.color':grey,'ytick.color':grey,
 'xtick.major.size':3,'ytick.major.size':3,'axes.axisbelow':True,'grid.color':faint,'grid.linewidth':.66,
 'axes.unicode_minus':False,'legend.frameon':False,'axes.titlepad':12,'axes.labelpad':8})
def rd(name):return pd.read_csv(name+'.csv',float_precision='round_trip')
def save(fig,name,lang):
    fig.savefig(f'figures/{name}.{lang}.png',dpi=162)
    if 'check' in sys.argv:fig.savefig(f'../work/{name}.{lang}.png',dpi=88)
    plt.close(fig)
def design(f,tag,title,subtitle):
    f.text(.045,.927,tag,fontsize=10,color=green,weight='bold')
    f.text(.045,.823,title,fontsize=18,weight='bold')
    f.text(.045,.748,subtitle,fontsize=11,color=grey)
def visit(lang):
    zh=lang=='zh';f,(a,b)=plt.subplots(1,2,figsize=(12.3,5.35),gridspec_kw={'width_ratios':[1,1.19]})
    f.subplots_adjust(left=.091,right=.95,top=.596,bottom=.217,wspace=.27)
    design(f,'A    /    X    ·    Neon 128k    ·    '+('实际速度角' if zh else 'Velocity clock'),
        '五个连续步末落在界内，原 8k 网格恰好全部漏过' if zh else 'The original 8k grid missed all five inside steps',
        '同一条轨迹，每个积分步约 1.06 小时。零点对应第 1423.1009375 段。' if zh else 'One trajectory, about 1.06 hours per step. Step zero is at 1423.1009375.')
    d=rd('A-local');u=d.query('-5<=index<=3')
    a.axhspan(0,.041,facecolor='#e2f4ed')
    a.axhline(0,c=ink,lw=1.0);a.grid(axis='y')
    a.scatter(u['index'],u.margin,c=np.where(u.margin>0,green,amber),s=48,zorder=3)
    a.set(xlim=(-5.5,3.5),ylim=(-.045,.041),xticks=np.arange(-5,4),yticks=[-.04,-.02,0,.02,.04])
    a.set_title('距阈值的余量 (°)' if zh else 'Margin inside threshold (°)',loc='left',fontsize=12)
    a.set_xlabel('相对步号' if zh else 'Relative step')
    a.text(-1,.031,'+0.02558°',ha='center',va='center',color=green,weight='bold')
    b.axvspan(-3.4,1.4,facecolor='#e2f4ed')
    b.set_title('采样点落在哪里？' if zh else 'Where do the samples fall?',loc='left',fontsize=12)
    for j,n in enumerate([128000,32000,16000,8000]):
        sel=d[(d['index'].abs()<=8)&(((d['index']+12920)%(128000//n))==0)]
        b.plot([-8,8],[j,j],color=faint,lw=.9,zorder=1)
        b.scatter(sel['index'],np.zeros(len(sel))+j,c=np.where(sel.margin>=0,green,amber),s=43,zorder=3)
        num=int((sel.margin>=0).sum())
        b.text(9,j,('%d 点'%num if zh else str(num)),color=green if num else amber,weight='bold',va='center')
    b.set(xticks=range(-8,9,4),xlim=(-8.75,11.2),ylim=(3.5,-.5),yticks=[0,1,2,3],yticklabels=['128k','32k','16k','8k'])
    b.spines['left'].set_visible(False);b.tick_params(axis='y',length=0)
    b.set_xlabel('相对步号' if zh else 'Relative step')
    f.text(.045,.048,'绿色为界内，橙色为界外。漏检会让更早的越线成为记录中的最后一次。' if zh else 'Green points are inside. Orange points are outside. Missing the visit leaves an earlier exit as the last one.',color=grey,fontsize=10)
    save(f,'sampling',lang)
def phase(lang):
    zh=lang=='zh';f,(a,b)=plt.subplots(1,2,figsize=(12.3,5.8),gridspec_kw={'width_ratios':[1,1.10]})
    f.subplots_adjust(left=.088,right=.955,bottom=.235,top=.615,wspace=.225)
    design(f,'B    /    1500 – 1900    ·    '+('同一起点，同一后续步数' if zh else 'Same seed and future step count'),
     'Y 组的角度差出现在末段，D 组两套程序仍然接近' if zh else 'Late angular separation in Y, close agreement in D',
     'Y 只移除 11∶2，D 同时移除 10∶2 和 11∶2。两组均未观察到越过 ±180°。' if zh else 'Y removes 11:2 and D removes both 10:2 and 11:2. Neither arm showed an observed crossing of ±180°.')
    d=rd('traces');w=d.query('arm=="Y" and seed=="C128" and n==128000 and t>=1800')
    a.plot(w.t,abs(w.gap),c=blue,lw=1.55)
    a.fill_between(w.t.to_numpy(),0,abs(w.gap).to_numpy(),facecolor=blue,alpha=.12)
    p=w.loc[w.gap.abs().idxmax()]
    a.scatter([p.t],[abs(p.gap)],s=36,c=amber,zorder=3)
    a.annotate('36.69°   /   1884',xy=(1884,abs(p.gap)),xytext=(1830,36),fontsize=10.5,color=amber,weight='bold',arrowprops={'arrowstyle':'-','color':amber})
    a.axhline(10,c=grey,lw=.75,ls='--')
    a.set_title('Y · C128，后续 128k 的逐段角差' if zh else 'Y · C128, 128k continuation',loc='left',fontsize=12)
    a.set(xlim=(1800,1900),ylim=(0,40),xticks=range(1800,1901,20),yticks=[0,10,20,30,40])
    a.set_ylabel('程序间绝对角差 (°)' if zh else 'Absolute gap between codes (°)')
    a.set_xlabel('段界' if zh else 'Boundary')
    r=rd('programs').query('rate=="1_edge" and obs=="canonical"')
    b.set_title('全窗内每种起点的最大段界角差' if zh else 'Peak edge gaps across the full window',loc='left',fontsize=12)
    b.set_xscale('log');b.set_xlim(1e-6,1e2);b.grid(axis='x')
    for j,(n,shape) in enumerate([(96000,'o'),(128000,'D')]):
        for arm,color in [('Y',blue),('D',green)]:
            for k,s in enumerate(['C96','C128','N96','N128']):
                x=r.query('seed==@s and n==@n and arm==@arm').peak_val.iat[0]
                b.scatter([x],[k+j*.23-.115],marker=shape,c=color,s=42,edgecolor='white',linewidth=.3,zorder=3)
    b.set_yticks(range(4),['C96','C128','N96','N128']);b.set_ylim(3.57,-.57)
    b.set_xticks([1e-6,1e-4,1e-2,1,100],['0.000001','0.0001','0.01','1','100'])
    b.set_xlabel('程序间最大绝对角差 (°)，对数刻度' if zh else 'Peak gap between codes (°), log scale')
    for x,col,txt in [(.485,green,'D'),(.557,blue,'Y')]:
        f.text(x,.052,'● '+txt,color=col,weight='bold',fontsize=11)
    f.text(.66,.052,'● 96k      ◆ 128k',color=ink,fontsize=11)
    f.text(.045,.052,'C 和 N 标记起点来源，后缀为交接前的千步数。' if zh else 'C and N identify the start. Suffixes are past grids in thousands.',color=grey,fontsize=9.8)
    save(f,'programs',lang)
for lang in ['zh','en']:visit(lang);phase(lang)
