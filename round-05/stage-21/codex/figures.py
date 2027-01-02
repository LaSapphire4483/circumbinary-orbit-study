"""Plots of observed strengths, physical phase pairs and timing interactions."""
from summarize import *
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.colors import ListedColormap,BoundaryNorm
mpl.rcParams.update({'font.family':['DejaVu Sans','Noto Sans CJK JP'],'axes.unicode_minus':False,'font.size':10.5,
 'text.color':'#173850','axes.labelcolor':'#173850','xtick.color':'#456075','ytick.color':'#456075',
 'axes.spines.right':False,'axes.spines.top':False,'axes.spines.bottom':False,'axes.spines.left':False,
 'savefig.facecolor':'#fcfcf8','axes.facecolor':'#fcfcf8','figure.facecolor':'#fcfcf8'})
ink='#123c5b';warm='#b44826';cool='#00736b';sub='#58768a'
g=rd('observations');v=g[(g.n==128000)&(g.kind=='carry')&g.valid]
v=v.merge(rd('tests/paired').query("kind=='carry' and usable")[['id','window','arm']],on=['id','window','arm'])
p=rd('timing');p=p[(p.kind=='carry')&(p.n==128000)&(p.field=='q')&p.valid]
phases=['ref','mS-','mS+','mL-','mL+','w-','w+']
def style(ax):
    ax.grid(axis='y',lw=.7,color='#d5e0e2');ax.set_axisbelow(True);ax.tick_params(length=0,pad=5)
def render(lang):
    def say(a,b):return a if lang=='zh'else b
    def title(f,x,y):
        f.text(.055,.93,x,fontsize=15.5,color=ink,weight='bold')
        f.text(.055,.878,y,fontsize=10.5,color=sub)
    def finish(f,name):f.savefig('figures/'+name+'.'+lang+'.png',dpi=155);plt.close(f)
    f,axs=plt.subplots(2,2,figsize=(9.3,6.1),sharex=True)
    f.subplots_adjust(left=.11,right=.96,bottom=.13,top=.77,hspace=.25,wspace=.24)
    title(f,say('七档移除强度下的长度比和残余','Length ratio and residual over seven removal strengths'),
          say('后五段 · 每段 128,000 步 · 虚线为长度对数比的端点连线','Final five segments · 128,000 steps per segment · dashed lines join the endpoints of q'))
    for k,h in enumerate(['C128','N96']):
        a,b=axs[:,k]
        for ax in (a,b):style(ax)
        a.set_title(h,loc='left',weight='bold',color=ink)
        for s,(col,marker) in enumerate([(cool,'s'),(warm,'o')]):
            r=v[(v.center==k*2+s)&(v.window=='late')&(v.phase=='ref')&v.arm.str.startswith('r')].sort_values('arm')
            x=r.arm.str[1:].astype(int).to_numpy()/32*100
            a.plot(x,r.q,color=col,marker=marker,markerfacecolor='white',lw=1.7,markersize=5,label=['C','N'][s]+say(' 起点',' start'))
            a.plot([0,100],[r.q.iloc[0],r.q.iloc[-1]],color=col,lw=1.1,ls='--',alpha=.78)
            b.plot(x,100*r.rho,color=col,marker=marker,markerfacecolor='white',lw=1.7,markersize=5)
        b.axhline(2,color=sub,linestyle=':',lw=1.45)
        b.set_xticks([0,12.5,25,50,75,100],['0','12.5','25','50','75','100'])
        b.set_xlabel(say('移除比例 (%)','Removal (%)'))
    f.legend(*axs[0,0].get_legend_handles_labels(),loc='upper right',ncol=2,bbox_to_anchor=(.97,.861),fontsize=9,frameon=False)
    axs[0,0].set_ylabel('q = ln(a₁/b₁)');axs[1,0].set_ylabel(say('残余 ρ (%)','Residual ρ (%)'))
    finish(f,'strength')
    f,axs=plt.subplots(1,2,figsize=(9.3,5.6),sharey=True)
    f.subplots_adjust(left=.19,right=.96,bottom=.17,top=.755,wspace=.11)
    title(f,say('同一内角变化，两种初相制备','Matched changes of the inner angle'),
      say('后五段残余 ρ · N 提供起点 · 每段 128,000 步 · 单元格为百分数','Residual ρ in the final five segments · N starts · 128k steps per segment · cells in percent'))
    labels=[say('原相位','Reference'),'ΔM  −0.01°','ΔM  +0.01°','ΔM  −9°','ΔM  +9°','Δϖ  −45°','Δϖ  +45°']
    for k,ax in enumerate(axs):
        mat=np.full((7,3),np.nan)
        for i,phase in enumerate(phases):
            for j,arm in enumerate(['r00','r16','r32']):
                x=v[(v.center==k*2+1)&(v.window=='late')&(v.phase==phase)&(v.arm==arm)]
                if len(x):mat[i,j]=x.rho.iloc[0]*100
        c=ListedColormap(['#c2e7df','#f2d6b8','#da8554','#95381e'])
        c.set_bad("#d8e0e2")
        ranks=np.digitize(mat,[2.,10.,50.],right=True)
        ax.imshow(np.where(np.isfinite(mat),ranks,np.nan),cmap=c,vmin=0,vmax=3,aspect='auto')
        for (i,j),a in np.ndenumerate(mat):
            ax.text(j,i,f'{a:.3f}' if np.isfinite(a) else '—',ha='center',va='center',color='white'if a>50 else ink,weight='bold',fontsize=10)
        ax.set_title(['C128','N96'][k],loc='left',weight='bold',color=ink)
        ax.set_xticks([0,1,2],['0%','50%','100%'])
        ax.set_yticks(range(7),labels);ax.tick_params(length=0,pad=7)
        ax.set_xticks(np.arange(.5,3,1),minor=True);ax.set_yticks(np.arange(.5,7,1),minor=True)
        ax.grid(which='minor',color='#fcfcf8',lw=1.8);ax.tick_params(which='minor',length=0)
        ax.set_xlabel(say('10:2 项移除比例','Fraction of the 10:2 term removed'))
    f.text(.19,.034,say('青色 ≤2%     浅橙 >2–10%     橙色 >10–50%     深红 >50%     灰色为无有效配对','Teal ≤2%     Apricot >2–10%     Orange >10–50%     Dark red >50%     Gray unavailable'),color=sub,fontsize=9.5)
    finish(f,'phase')
    f,axs=plt.subplots(2,1,figsize=(9.2,5.8),sharex=True)
    f.subplots_adjust(left=.13,right=.96,bottom=.12,top=.77,hspace=.31)
    title(f,say('按时间分开移除，效果能相加吗？','Do early and late interventions add?'),
             say('每段 128,000 步 · 第 1730 段界后才开始第二次渐退','128,000 steps per segment · the second taper starts after boundary 1730'))
    for j,ax in zip([1,3],axs):
        style(ax);s=p[(p.center==j)&(p.window.str.isnumeric())].sort_values('window')
        ax.axhline(0,color=sub,lw=.9);ax.axvline(1730,color=sub,lw=1,ls=':')
        ax.plot(s.window.astype(int),s.full,color=ink,lw=2,marker='o',ms=3,label=say('全程效果','Full effect'))
        ax.plot(s.window.astype(int),s.early+s.late,color=warm,lw=1.8,ls='--',label=say('早期加晚期','Early + late'))
        ax.plot(s.window.astype(int),s.interaction,color=cool,lw=1.4,ls='-.',label=say('交互','Interaction'))
        ax.set_ylabel(('C128' if j==1 else 'N96')+' · N\nΔq')
    f.legend(*axs[0].get_legend_handles_labels(),loc='upper center',bbox_to_anchor=(.53,.854),ncol=3,frameon=False)
    ax.set_xticks(np.arange(1720,1741,2));ax.set_xlabel(say('段界','Segment boundary'))
    finish(f,'timing')
for language in ('zh','en'):render(language)
