"""Rebuild the bilingual review figures from the paired tables."""
import numpy as np,pandas as pd
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt,font_manager as fm
from matplotlib.text import Text
from matplotlib.ticker import FormatStrFormatter
font=fm.FontProperties(fname='/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc').get_name()
mpl.rcParams.update({'font.family':[font,'DejaVu Sans'],'axes.unicode_minus':False,'font.size':10.5,'figure.dpi':135})
navy,grey,teal,rust,bg,grid='#142F46','#506776','#006D69','#AE4925','#FBFAF6','#DFE5E3'
ev=pd.read_csv('events.csv')
joint=pd.read_csv('joint-angles.csv')
fine=pd.read_csv('transitions.csv')
def style(a):
    a.set_facecolor(bg)
    for s in a.spines.values():s.set_visible(False)
    a.grid(True,axis='y',color=grid,lw=.9)
    a.tick_params(axis='both',colors=grey,pad=7,length=0)
    a.set_axisbelow(True)
def draw(lang):
    def t(zh,en):return zh if lang=='zh' else en
    f=plt.figure(figsize=(12,9.2),facecolor=bg)
    def label(x,y,s,size=11,c=navy,weight='normal',ha='left'):
        f.text(x,y,s,fontsize=size,ha=ha,color=c,weight=weight)
    label(.061,.949,t('11∶2 移除后，两组都观测到第 1500 段，仍未越线','Neither arm without 11:2 crossed by boundary 1500'),20,navy,'bold')
    label(.061,.907,t('V1 初相 9     /     两套积分器，各用两档步数     /     16 条独立计算的轨迹','V1 phase 9     /     Two solvers and two step counts     /     16 computed paths'),11,grey)
    label(.061,.839,t('首次外角越线的段界','First outer-angle crossing at the boundaries'),15,navy,'bold')
    a=f.add_axes([.181,.585,.757,.208]);style(a)
    names=[t('F   保留两项','F   Full'),t('X   仅去 10','X   Drop 10'),t('Y   仅去 11','Y   Drop 11'),t('D   同时移除','D   Drop both')]
    a.set_yticks([3,2,1,0],names);a.set_xlim(1298,1513);a.set_ylim(-.4,3.45)
    a.set_xticks([1300,1340,1384,1423,1460,1500])
    a.xaxis.set_major_formatter(FormatStrFormatter('%.0f'))
    a.axvline(1500,ls='--',lw=.9,c=grey)
    for j,arm in enumerate(['full','drop10','drop11','both']):
        h=ev[ev.arm==arm];assert h['T'].nunique()==1 and h.sign.nunique()==1
        val=int(h['T'].iloc[0]);y=3-j
        if val>0:
            a.plot([1300,val],[y,y],color=rust,lw=3,solid_capstyle='round')
            a.scatter([val],[y],color=rust,s=58,zorder=3)
            a.text(val+4,y,str(val)+t('   负向','   negative'),va='center',color=rust,weight='bold')
        else:
            a.plot([1300,1500],[y,y],color=teal,lw=2.5,solid_capstyle='round')
            a.scatter([1500],[y],fc=bg,ec=teal,lw=2,s=80,zorder=3)
            a.text(1494,y,t('到期未越线','No crossing observed'),ha='right',va='center',color=teal,backgroundcolor=bg)
    label(.061,.469,t('越线前的角度交互（度）','Angular interaction before onset (°)'),14,navy,'bold')
    label(.552,.469,t('仅去 10 时的短暂返回（度）','Brief returns after removing 10 (°)'),14,navy,'bold')
    label(.061,.431,t('四种计算在此窗的最大跨度为 0.012°','The four estimates span at most 0.012° here.'),10.5,grey)
    label(.552,.431,t('以 Neon 128k 为例，每段采样 64 次','Neon 128k example at 64 samples per segment'),10.5,grey)
    b=f.add_axes([.12,.198,.339,.197]);style(b)
    v=joint[joint.edge<=1383]
    b.plot(v.edge,v.I_min,c=teal,lw=1.65)
    b.fill_between(v.edge,v.I_min,v.I_max,color=teal)
    b.axhline(0,lw=.8,c=grey)
    b.set_xlim(1298,1385);b.set_ylim(-225,148);b.set_yticks([-200,-100,0,100]);b.set_xticks([1300,1320,1340,1360,1383]);b.xaxis.set_major_formatter(FormatStrFormatter('%.0f'))
    for e in (1321,1375,1383):
        v1=v[v.edge==e].I_min.iloc[0];b.scatter(e,v1,color=teal,s=24,zorder=3)
    c=f.add_axes([.612,.198,.322,.197]);style(c)
    u=fine[(fine.arm=='drop10')&(fine.team=='N')&(fine.n==128000)&(fine.channel=='canonical')&fine.boundary.between(1422.53,1423.12)]
    c.axhline(-180,lw=1.4,ls='--',c=rust)
    c.plot(u.boundary,u.angle,c='#748895',lw=.93)
    c.scatter(u.boundary,u.angle,c=np.where(u.angle<-180,rust,teal),s=16,zorder=4)
    c.set_xlim(1422.5,1423.14);c.set_xticks([1422.55,1422.8,1423.05]);c.xaxis.set_major_formatter(FormatStrFormatter('%.2f'))
    c.set_yticks([-220,-200,-180,-160,-140]);c.set_ylim(-235,-125)
    label(.061,.101,t('横轴为段界坐标。左下取 D − X − Y + F 的展开角差，右下橙色点低于 −180°。','Axes use segment coordinates. Left shows D − X − Y + F in unwrapped angles. Orange points fall below −180°.'),10.5)
    label(.061,.056,t('空心点仅表示观测截止。两个首次时间仍未知，无法判定时间交互的正负。','Open circles mark censoring. Two unknown event times leave the sign of the timing interaction unresolved.'),10,grey)
    f.canvas.draw();r=f.canvas.get_renderer();texts=[u for u in f.findobj(Text) if u.get_text() and u.get_visible()]
    bad=[j.get_text()for j in texts if not all(f.bbox.contains(*p)for p in j.get_window_extent(r).get_points())]
    clashes=[(q.get_text(),r1.get_text())for k,q in enumerate(texts)for r1 in texts[:k] if q.get_window_extent(r).overlaps(r1.get_window_extent(r)) and q.get_text()!=r1.get_text()]
    print(lang,'bounds',bad,'overlap',clashes,'zoom',u.angle.min(),u.angle.max())
    f.savefig(f'figures/comparison.{lang}.png',dpi=155)
    plt.close(f)
for k in ['zh','en']:draw(k)
