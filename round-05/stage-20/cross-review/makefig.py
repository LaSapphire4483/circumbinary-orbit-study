"""Build static fallbacks and small interactive tables for the private report. All curves are sampled."""
from common import *
from timing import values,load20
from phase import back
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
import json
mpl.rcParams.update({'font.family':['DejaVu Sans','Noto Sans CJK JP'],'axes.unicode_minus':False,'font.size':11,
    'text.color':'#18354a','axes.labelcolor':'#19384f','xtick.color':'#4c617a','ytick.color':'#4c617a',
    'axes.spines.right':False,'axes.spines.top':False,'axes.spines.bottom':False,'axes.spines.left':False,
    'savefig.facecolor':'#fcfcf8','axes.facecolor':'#fcfcf8','figure.facecolor':'#fcfcf8'})
blue='#163d63';teal='#00766c';red='#b6481f';steel='#597287'
def style(a):
    a.grid(axis='y',color='#d4dede',lw=.78)
    a.tick_params(length=0,pad=5);a.set_axisbelow(True)
def draw(zh):
    def say(a,b):return a if zh else b
    f,(a,b,c)=plt.subplots(3,1,figsize=(9,6.45),gridspec_kw={'height_ratios':[1.25,1,.83]},sharex=True)
    f.subplots_adjust(left=.12,right=.95,bottom=.12,hspace=.35,top=.88)
    lab=say('两次抵消的低谷相隔 41.26 天','The two minima are 41.26 days apart')
    f.text(.055,.94,lab,fontsize=16,weight='bold',color=blue)
    f.text(.95,.94,'N96 · N     Y     128k',ha='right',fontsize=10,color=steel)
    for ax in [a,b,c]:
        style(ax)
        ax.set_xlim(-11,55)
        for x in times:ax.axvline(x,color='#afbbc0',ls=':',lw=1)
    a.plot(u,g[sel]*1000,color=blue,lw=2.4,label='Codex')
    a.scatter(u[::48],ng[sel][::48]*1000,facecolors='white',edgecolors=teal,linewidth=1.4,s=22,label='Neon',zorder=4)
    a.legend(loc='upper right',frameon=False,fontsize=9,ncol=2)
    a.set_ylabel(say('净响应 G','Net gain G')+'\n× 1,000')
    a.set_ylim(.0,1.72);a.set_yticks([0,.4,.8,1.2,1.6])
    for x,y,lab,off in zip(times,g[keys]*1000,[say('第一谷','Near'),say('中间峰','Peak'),say('主谷','Deepest')],[(-5,-18),(-2,12),(12,-14)]):
        a.scatter(x,y,color=blue,s=24,zorder=5)
        a.annotate(lab+'  '+format(y,'.3f'),(x,y),xytext=off,textcoords='offset points',ha='center',fontsize=9.5,weight='bold',color=blue)
    b.plot(u,1000*np.sqrt(l[sel]),color=red,lw=2,label=say('长度失配  √L','Length mismatch  √L'))
    b.plot(u,1000*np.sqrt(q[sel]),color=teal,lw=2.2,label=say('方向失配  √Q','Direction mismatch  √Q'))
    b.set_ylabel(say('两项','Components')+'\n× 1,000')
    b.set_ylim(-.02,1.59);b.set_yticks([0,.4,.8,1.2])
    b.legend(frameon=False,loc='upper right',fontsize=9)
    c.plot(u,r[sel],color=steel,lw=2)
    c.set_ylim(.19,.432);c.set_yticks([.22,.30,.38])
    c.set_ylabel(say('质心距离','Radius')+'\nAU')
    for arr,txt,offset in [(apo,say('远星点','Apoapsis'),(0,7)),(peri,say('近星点','Periapsis'),(0,11))]:
        for k in arr:
            if -11<day[k]<55:
                c.scatter(day[k],r[k],s=20,color=steel)
                c.annotate(txt,(day[k],r[k]),xytext=offset,textcoords='offset points',ha='center',fontsize=9,color=steel)
    c.set_xticks([-10,0,10,20,30,40,50])
    c.set_xlabel(say('距离等长夹区中点的天数','Days from the midpoint of the equal-length bracket'))
    f.savefig('valleys.'+('zh'if zh else 'en')+'.png',dpi=150)
    plt.close(f)
    f,axs=plt.subplots(1,2,figsize=(9,4.1),sharey=True)
    f.subplots_adjust(left=.12,right=.97,bottom=.22,top=.73,wspace=.18)
    f.text(.055,.89,say('去掉同一项，两组历史的反应不同','Removing the same term has different effects'),fontsize=15,color=blue,weight='bold')
    f.text(.055,.805,say('后五段  ·  柱为平均残余，虚线标记 2% 门槛','Final five segments  ·  bars show mean residuals, dashed line marks 2%'),fontsize=10.5,color=steel)
    for hist,ax in zip(['N96','C128'],axs):
        style(ax)
        ax.text(.02,.78,hist,transform=ax.transAxes,fontsize=12,color=blue,weight='bold')
        ax.axhline(2,color=steel,lw=1.4,ls='--',zorder=1)
        for idx,model in enumerate(['L0','L05','L1']):
            h=sf[(sf.seed==hist)&(sf.model==model)&(sf.window=='late')].rho.values*100
            ax.bar(idx,h.mean(),width=.52,color=teal if h.mean()<2 else red,zorder=2)
            ax.plot([idx,idx],[h.min(),h.max()],color=blue,lw=2.5)
            ax.text(idx,max(h.max()+.52,2.5),f'{h.min():.3f}–{h.max():.3f}%' if hist=='C128' else f'{h.min():.2f}–{h.max():.2f}%',ha='center',fontsize=9.2,color=blue)
        ax.set_ylim(0,16.5);ax.set_yticks([0,2,5,10,15])
        ax.set_xticks([0,1,2],['0%','50%','100%'])
        ax.set_xlabel(say('指定 10:2 项的移除比例','Fraction of the specified 10:2 term removed'),fontsize=10)
    axs[0].set_ylabel(say('残余比例 ρ (%)','Residual fraction ρ (%)'))
    f.savefig('strength.'+('zh'if zh else 'en')+'.png',dpi=150)
    plt.close(f)
if __name__=='__main__':
    n=128000
    x,y=[load20(team,3,n)[1][:n*6//100+1]for team in 'CN']
    z=read('B1_timing.csv').query('team=="N" and center==3 and n==128000 and rate==128000').iloc[0]
    g,_,l,q,*_=values(x);ng=values(y)[0]
    start=n*23//100
    day=(np.arange(len(g))+start-(z.left+z.right)/2)*DAY/n
    sel=(day>=-11.1)&(day<=55.1);u=day[sel]
    bg=back(n)[start:start+len(g),:2,:2].mean(1)
    r=mag(x[:,:2]-bg)
    apo=np.flatnonzero((r[1:-1]>r[:-2])&(r[1:-1]>r[2:]))+1
    peri=np.flatnonzero((r[1:-1]<r[:-2])&(r[1:-1]<r[2:]))+1
    keys=np.asarray([z.near,z.peak,z.i],int)-start
    times=day[keys]
    sf=read('B2_geometry.csv')
    display=sf[sf.window.isin(['1740','late','1730','full'])][['team','center','n','window','model','A','B','G','rho','q','offset','floor','share']]
    display.to_json('panel.json',orient='records',double_precision=13)
    print(times)
    for zh in (True,False):draw(zh)
