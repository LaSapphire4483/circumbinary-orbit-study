"""Figures use stored edge samples only. Curves between samples guide the eye."""
from pathlib import Path
import pandas as pd,numpy as np
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.ticker import FuncFormatter
from matplotlib.lines import Line2D
from matplotlib import font_manager
import os
os.chdir(Path(__file__).resolve().parent)
font=font_manager.FontProperties(fname='/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc').get_name()
fg='#17354B';grid='#dce5e7';paper='#fdfdfb';teal='#007663';amber='#b14c18';blue='#295da3';muted='#4c6976'
plt.rcParams.update({'font.family':[font,'DejaVu Sans'],'font.size':12,'figure.facecolor':paper,'axes.facecolor':paper,'text.color':fg,'axes.labelcolor':muted,'xtick.color':fg,'ytick.color':fg,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.bottom':False,'axes.spines.left':False,'axes.unicode_minus':True,'axes.formatter.useoffset':False})
c=pd.read_csv('curves.csv.gz').pivot(index='edge',columns='id',values='angle')
def choose(zh,en):return zh if lang=='zh' else en
def panel(ax,title,sub):
    ax.text(0,1.22,title,transform=ax.transAxes,fontsize=16,weight='bold',ha='left',va='bottom')
    ax.text(0,1.09,sub,transform=ax.transAxes,fontsize=11.8,color=muted,ha='left',va='bottom')
    ax.grid(axis='y',color=grid,lw=.85,zorder=0);ax.set_axisbelow(True);ax.tick_params(length=0,pad=6)
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v,_:f'{v:,.0f}°'.replace('-','−')))
def label(ax,x,y,s,col,ha='left',size=12):
    ax.text(x,y,s,color=col,fontsize=size,weight='bold',ha=ha,va='center')
def draw(ax,start,end,cols,colors,spec,mark=True):
    for name,color,sty in zip(cols,colors,spec):
        s=c.loc[start:end,name]
        ax.plot(s.index,s,color=color,ls=sty,lw=2.6,marker='o' if mark else '',markersize=4.8,zorder=3)
def border(ax,y):
    ax.axhline(y,color='#6a7e87',ls=(0,(4,3)),lw=1.25,zorder=1)
def dot(ax,key,ed,col):
    ax.scatter(ed,c.loc[ed,key],s=105,c=col,edgecolor=paper,linewidth=1.4,zorder=6)
def figure():
    fig=plt.figure(figsize=(11.3,8.2))
    return fig,fig.add_axes([.093,.588,.846,.30]),fig.add_axes([.093,.091,.846,.30])
def finish(fig,name):
    fig.savefig('figures/'+name+'.'+lang+'.png',dpi=168,facecolor=paper)
    plt.close(fig)
for lang in ['zh','en']:
    fig,a,b=figure()
    panel(a,choose('同在第 1477 段，一个向外越线，一个回到界内','At edge 1477 one path exits the band and another returns'),
          choose('第十一阶段原始轨迹   /   阴影为外角偏离在 ±180° 以内的区间','Stage 11 samples   /   Shading marks the band within ±180° of the reference angle'))
    a.axhspan(-180,180,color='#ebf2f2',zorder=-1);a.axvline(1477,color='#92a7b1',lw=1)
    a.set(xlim=(1471.8,1485.2),ylim=(-373,373),yticks=[-360,-180,0,180,360],xticks=np.arange(1472,1483,1))
    for y in [180,-180]:border(a,y)
    m='archive_mass_128000';k='archive_both_128000'
    draw(a,1472,1482,[m,k,'tol145'],[amber,muted,blue],['-','--','-'])
    for key,col in [(m,amber),('tol145',blue)]:dot(a,key,1477,col)
    label(a,1482.15,313,choose('仅三体补偿','Masses only'),amber)
    label(a,1482.15,-78,choose('四者均补偿','All four'),muted)
    label(a,1482.15,59,choose('另一组返回','Other ramp'),blue)
    label(a,1476.83,284,'+207.52°',amber,'right');label(a,1477.22,-255,'−157.99°',blue)
    panel(b,choose('相同的起止时间，改变渐退曲线的形状','Changing the ramp shape at fixed start and end times'),
          choose('主判据首次越线段界   /   两方各两档的读数都落在以下位置','First crossing edge   /   Identical readings in both teams’ two grids'))
    b.yaxis.set_major_formatter(mpl.ticker.ScalarFormatter())
    b.set(xlim=(1376,1410),ylim=(-.7,2.7),xticks=np.arange(1380,1409,4),yticks=[0,1,2])
    b.set_yticklabels(['+0.30','0','−0.30']);b.text(-.05,1.015,'ε',transform=b.transAxes,fontsize=13)
    for s,col,mark in [([1380,1380,1383],blue,'o'),([1390,1406,1390],teal,'D')]:
        b.plot(s,[2,1,0],color=col,lw=1.7,marker=mark,ms=8)
        for j,x in enumerate(s):label(b,x-.5 if (col==blue or x==1390) else x+.5,2-j,str(x),col,'right' if (col==blue or x==1390) else "left",11)
    b.annotate('',xy=(1390,2.15),xytext=(1406,2.15),arrowprops=dict(arrowstyle='->',color=teal,lw=1.2))
    b.text(1398,2.42,choose('提前 16 段  ·  247.95 年','16 edges earlier  ·  247.95 yr'),ha='center',color=teal,fontsize=11.6)
    label(b,1377.7,-.5,choose('短渐退  0.25 H','Short ramp  0.25 H'),blue,size=11.5)
    label(b,1398,-.5,choose('长渐退  0.50 H','Long ramp  0.50 H'),teal,size=11.5)
    finish(fig,'timing')
    fig,a,b=figure()
    P='P_128000';NP='b_w10_rk8_d_ord_epdbl_128000';K='K_128000';NK='b_w10_rk8_d_kahan_epdbl_128000'
    panel(a,choose('普通加法下，首次越线相差一段','Ordinary addition gives a one-edge difference'),
          choose('每段 128,000 步   /   两组都移除 10∶2 项   /   虚线为 −180° 判据','128,000 steps per segment   /   10∶2 term removed   /   Dashed line at −180°'))
    a.set(xlim=(1419.85,1427.4),ylim=(-388,7),yticks=[-360,-270,-180,-90,0],xticks=np.arange(1420,1427))
    border(a,-180);a.axvspan(1423,1424,color='#edf3f3',zorder=-1)
    draw(a,1420,1426,[P,NP],[amber,blue],['-','-'])
    for key,ed,col in [(NP,1423,blue),(P,1424,amber)]:dot(a,key,ed,col)
    label(a,1422.78,-245,choose('Neon  −185.08°','Neon  −185.08°'),blue,'right')
    label(a,1424.15,-132,'Codex  −182.97°',amber)
    label(a,1426.15,c.loc[1426,P]+8,'Codex',amber);label(a,1426.15,c.loc[1426,NP]-14,'Neon',blue)
    panel(b,choose('补偿加法下，两边都在第 1423 段越线，后来的轨迹仍会分开','Compensated paths cross together at 1423, then diverge'),
          choose('展开外角偏离   /   两条曲线在 1423 相差 0.020°，在 1500 相差 1,287.91°','Unwrapped offsets   /   Gap of 0.020° at 1423 and 1,287.91° at 1500'))
    b.set(xlim=(1412,1515),ylim=(-2000,108),yticks=[0,-450,-900,-1350,-1800],xticks=[1415,1423,1435,1445,1455,1465,1475,1485,1500])
    b.axvline(1423,color='#92a7b1',lw=1);border(b,-180)
    draw(b,1413,1500,[K,NK],[amber,blue],['-','--'],False)
    dot(b,K,1423,teal)
    for id,col,nm in [(K,amber,'Codex'),(NK,blue,'Neon')]:
        y=c.loc[1500,id];dot(b,id,1500,col);label(b,1501.6,y+90,nm,col);label(b,1501.6,y-110,f'{y:,.1f}°'.replace('-','−'),col,size=10.8)
    b.set_xlabel(choose('全局段界编号','Global edge index'),labelpad=9)
    finish(fig,'probes')
