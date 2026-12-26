from pathlib import Path
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt,font_manager as fm
font='/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc'
if Path(font).exists():fm.fontManager.addfont(font);plt.rcParams['font.family']=fm.FontProperties(fname=font).get_name()
ink='#132e45';blue='#235e97';sea='#077260';orange='#aa5618';pink='#973451';grey='#53687b'
plt.rcParams.update({'font.size':11,'text.color':ink,'xtick.color':grey,'ytick.color':grey,'axes.spines.top':False,
 'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False,'xtick.major.size':0,'ytick.major.size':0})
e=pd.read_csv('extra/completion/events.csv');b=pd.read_csv('extra/cadence/events.csv')
for lang in ['zh','en']:
 def tr(a,b):return a if lang=='zh' else b
 fig=plt.figure(figsize=(10.7,6.4))
 fig.text(.06,.902,tr('去掉 11∶2 目标项后，12 次晚期计算均未见外角失锁','No outer unlock in 12 late runs with the target term removed'),fontsize=17,weight='bold')
 fig.text(.06,.838,tr('7 号初相   /   同一系统的 6 个起点 × 2 种步长   /   累计首次失锁次数','Phase 7   /   Six correlated starts at two resolutions   /   Cumulative first unlocks'),color=grey,fontsize=11.7)
 ax=fig.add_axes([.092,.232,.705,.52])
 lo=19061.1213;hi=23245.269879;cut=21974.52846
 ax.axvspan(cut,hi,color='#f0f3f6')
 ax.axvline(cut,c=grey,ls='--',lw=1)
 ax.set_xlim(lo-40,hi+55);ax.set_ylim(-.6,13)
 ax.grid(axis='y',color='#e0e6eb');ax.set_axisbelow(True)
 ax.set_yticks(np.arange(0,13,2));ax.tick_params(pad=7)
 ax.set_xticks([lo,20000,21000,cut,hi],['19,061','20,000','21,000','21,975','23,245'])
 for i,(tag,col,nm) in enumerate([('direct',blue,tr('原模型','Direct')),('sham',orange,tr('假干预','Sham')),('half',pink,tr('保留一半','Half')),('off',sea,tr('去除目标项','Removed'))]):
    for k,df in enumerate([b,e]):
        v=np.sort(df[df.arm==tag].raw.dropna())
        ax.step(np.r_[lo,v,hi],np.r_[0,np.arange(len(v))+1,len(v)],where='post',lw=[1.35,2.55][k],ls=[':','-'][k],color=col,alpha=[.8,1][k])
    ax.text(hi+110,len(v),f'{nm}   {len(v)}/12',va='center',fontsize=11.5,color=col,weight='bold')
 ax.text((cut+hi)/2,6.2,tr('续算区间','Extended run'),ha='center',color=grey)
 ax.text((cut+hi)/2,5.05,tr('原始停机记录保留','Stops retained'),ha='center',color=grey,fontsize=10)
 fig.text(.06,.116,tr('横轴为模拟年份。实线与点线分别每 4 步与每 8 步施加校正。两者最终计数相同，但假干预例外不同。','Horizontal axis in years. Solid and dotted lines apply the correction every four and eight steps. Sham exceptions differ.'),fontsize=10.4)
 fig.text(.06,.056,tr('第 19,061 年才开始改变引力项。不能由此推断更早的激发机制或无限时间稳定性。','Intervention begins at year 19,061. Earlier excitation and long-term stability are outside this test.'),fontsize=10.4,color=grey)
 fig.savefig('extra/late.'+lang+'.png',dpi=144);plt.close(fig)
