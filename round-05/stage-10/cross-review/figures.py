"""Draw observed edge indices and separate follow-up limits. No interpolation."""
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt, font_manager as fm
import pandas as pd,numpy as np
from pathlib import Path
from matplotlib.lines import Line2D
fam=fm.FontProperties(fname='/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc').get_name()
navy='#12324a';muted='#456378';teal='#007463';orange='#b24a1a';azure='#315eaa';edge='#d4e3ea'
table=pd.read_csv('audit.csv',dtype={'setting':str})
arms=['base','step0','step25','step50','step75','step100','ramp25','ramp50','ramp75','full']
trials=['m494','m497','step50','m503','m506','w02','w10']
for lang in ('zh','en'):
    zh=lang=='zh'
    tr=lambda a,b:a if zh else b
    mpl.rcParams.update({'font.family':[fam,'DejaVu Sans'] if zh else 'DejaVu Sans','text.color':navy,'axes.labelcolor':muted})
    def chart(name,title,sub,items,labels,series,note):
        f=plt.figure(figsize=(11.9,8.0 if name=='timing' else 6.65))
        f.text(.044,.95,title,fontsize=18,weight='bold',va='top')
        f.text(.044,.88,sub,fontsize=11,color=muted,va='top')
        ax=f.add_axes([.235,.152,.702,.58])
        ax.set_xlim(1366,1474);ax.set_ylim(len(items)-.47,-.56)
        ax.spines[:].set_visible(False)
        ax.tick_params(labelcolor=muted,pad=9,length=0,labelsize=10.5)
        ax.set_yticks(range(len(items)),labels)
        ticks=[1370,1380,1390,1400,1410,1420,1430,1440,1450]
        ax.set_xticks(ticks+[1466],[str(z) for z in ticks]+[tr('至 1500 未越线','No hit by 1500')])
        for v in ticks:ax.axvline(v,color=edge,lw=.85,zorder=-1)
        for i in range(len(items)):
            if i%2==0:ax.axhspan(i-.48,i+.48,color='#f4f8fa',zorder=-2)
        ax.axvline(1456,color=muted,lw=1,ls=(0,(2,3)))
        ax.axvspan(1457,1474,color='#eaf3f1',zorder=-1)
        handles=[]
        for dy,(who,setting,label,c,marker) in zip(np.linspace(-.3,.3,len(series)),series):
            z=table[(table.start==1300)&(table.team==who)&(table.setting==setting)].set_index('arm')
            handles.append(Line2D([0],[0],marker=marker,ls='',color=c,label=label,markersize=6))
            for i,key in enumerate(items):
                if key not in z.index:continue
                val=z.loc[key,'raw']
                ax.scatter(val if val>0 else 1466,i+dy,s=29,marker=marker,facecolor=c if val>0 else 'white',edgecolor=c,lw=1.05,zorder=3)
        f.legend(handles=handles,frameon=False,loc='center',bbox_to_anchor=(.50,.79),ncol=len(handles),fontsize=10,handletextpad=.28,columnspacing=1.6)
        f.text(.044,.035,note,fontsize=10.2,color=muted)
        f.savefig('figures/'+name+'.'+lang+'.png',dpi=158);plt.close(f)
    labels=[tr('原引力','Unmodified')]+[tr('瞬间移除','Instant')+'    '+f'{m:.2f}' for m in [0,.25,.50,.75,1]]+[tr('半段渐退','Half ramp')+'    '+f'{m:.2f}' for m in [.25,.5,.75]]+[tr('整段渐退    0.50','Full ramp    0.50')]
    chart('timing',tr('同一中点，改变移除历时可以改变失锁先后','Changing the duration can reverse the timing of loss'),
          tr('左侧小数是从段界 1300 算起的移除中点。实心点为首次失锁段界，空心点只表示截止时仍未失锁。',
             'Rows give the midpoint relative to edge 1300. Filled markers show first crossings. Open markers show the cutoff.'),
          arms,labels,[('Codex','32000','Codex 32k',teal,'o'),('Codex','64000','Codex 64k',teal,'D'),
              ('Neon','tol12','Neon tol12',orange,'o'),('Neon','tol13','Neon tol13',orange,'s'),('Neon','rk8_64k','Neon RK8 64k',orange,'D')],
          tr('每段约 15.50 年。图中只列双方主试验。中点 0.25 的半段渐退分散最明显，后续加密结果见正文。','One segment spans 15.50 years. Primary runs only. The half ramp at 0.25 has the widest spread. See text for refinements.'))
    if 'post' not in set(table.team):continue
    labels=[tr('提前 33.96 天','33.96 days earlier'),tr('提前 16.98 天','16.98 days earlier'),tr('在 1300.5 瞬间移除','Instant at 1300.5'),tr('推迟 16.98 天','16.98 days later'),tr('推迟 33.96 天','33.96 days later'),tr('渐退 0.02 段','Ramp of 0.02 segment'),tr('渐退 0.10 段','Ramp of 0.10 segment')]
    original=table
    table=table.copy()
    table.loc[(table.arm=='step50')&(table.setting=='64000')&(table.team=='Codex'),'team']='post'
    chart('probes',tr('切换推迟约 17 天，两组计算都在 1375 越线','A 17-day delay puts the first crossing at edge 1375'),
          tr('前五行只改瞬间移除的时刻。末两行把渐退中点固定在 1300.5。空心点表示到截止未越线。','First five rows vary the instant of removal. Last two fix the ramp midpoint at 1300.5. Open circles mark censored runs.'),
          trials,labels,[('Neon','tol13','Neon tol13',orange,'o'),('Neon','rk8_64k','Neon RK8 64k',orange,'D'),
                         ('post','64000','Codex 64k',azure,'o'),('post','96000','Codex 96k',azure,'D')],
          tr('Neon 的条件探针与 Codex 读过结果后的复算。中心点的 Codex 64k 来自独立封存记录。额外加密见正文。','Neon probes and Codex follow-up. The central Codex 64k run was sealed before exchange. See text for finer settings.'))
    table=original
