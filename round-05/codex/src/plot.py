from diagnosis import *
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.ticker import MaxNLocator
ink='#132d47';steel='#435e72';grid='#dce5ec';blue='#2266a1';teal='#008573';orange='#c25120';gold='#a56400'
def readtable(fn):
    with open('data/'+fn+'.csv') as f:return list(csv.DictReader(f))
def plot(zh):
    def L(a,b):return a if zh else b
    font='DejaVu Sans'
    if zh:
        font=fm.FontProperties(fname='/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc').get_name()
    plt.rcParams.update({'font.family':font,'font.size':11,'axes.spines.right':False,'axes.spines.top':False,
        'axes.edgecolor':'#adbece','axes.labelcolor':steel,'axes.titlesize':13,'axes.titleweight':'bold',
        'text.color':ink,'axes.titlecolor':ink,'ytick.color':steel,'xtick.color':steel,'axes.unicode_minus':False,'legend.frameon':False})
    fig,axes=plt.subplots(2,2,figsize=(13.2,8.65))
    fig.subplots_adjust(top=.825,bottom=.12,hspace=.52,wspace=.26,left=.083,right=.964)
    fig.text(.04,.936,L('4.3 AU   |   经验模型为何提前失去锁定','4.3 AU   |   Why the empirical model loses lock'),fontsize=21,weight='bold')
    fig.text(.04,.886,L('上排检验外伴的出差共振。下排检验标定轨道与内双星的 11∶2 角，属于事后探索。','Top row   •   Evection with the outer companion.      Bottom row   •   Exploratory 11:2 test with the inner binary.'),fontsize=12,color=steel)
    for ax in axes.flat:
        ax.grid(axis='y',lw=.8,color=grid);ax.set_axisbelow(True);ax.tick_params(length=3,pad=5)
    ax,bx,cx,dx=axes.flat
    c,e,g,fit,w,n,T,k,scale=model('I2')
    zero=bound('I2')['zero_yr']*.001
    t=np.linspace(0,T,400)
    bound_y=(scale*g.max()*np.exp(k*t)-n)/w+1.2
    ax.set_title(L('A    经验模型允许的最大相角速度上界','A    Upper bound on the model angle rate'),loc='left',pad=12)
    ax.plot(t*.001,bound_y,c=blue,lw=2.6)
    ax.fill_between(t*.001,np.minimum(0,bound_y),0,color='#fbe4d8')
    ax.axhline(0,color=steel,lw=1)
    ax.scatter([zero],[0],color=orange,zorder=5,s=32)
    ax.text(zero+1,1.8,L('15.61 千年','15.61 kyr'),color=orange,weight='bold')
    ax.text(26.7,-4,L('必然绕转','Forced drift'),color=orange,ha='right')
    ax.set(xlim=(0,28),ylim=(-14,18),ylabel=L('半角速度上界 / W','Upper bound on (dθ/dt) / 2W'),xlabel=L('时间（千年）','Time (kyr)'))
    bx.set_title(L('B    四体积分的末段相角仍在摆动','B    Late evection angle in four-body runs'),loc='left',pad=12)
    for i,color in [(0,blue),(15,orange),(7,teal)]:
        t,q=load('I2_%02d_500'%i);bc=q[:,:2].mean(axis=1)
        z=vec(q[:,2]-bc)*np.exp(-1j*meanlong(q[:,3]-bc))
        th=np.unwrap(np.angle(gaussian_filter1d(z,15)**2));late=t>.8*t[-1]
        th=np.degrees(th[late]);th-=360*round((np.mean(th)-180)/360)
        bx.plot(t[late]*.001,th,lw=1.6,color=color,label=L('相位 ','Phase ')+str(i))
    bx.set(xlim=(.8*T*.001,T*.001),ylim=(109,260),xlabel=L('时间（千年）','Time (kyr)'),ylabel=L('平滑后的出差共振角（度）','Smoothed evection angle (deg)'))
    bx.legend(ncol=3,loc='upper center',fontsize=10,columnspacing=1.2)
    cx.set_title(L('C    同样的标定目标，不同的进动曲线','C    Calibration curves at fixed separations'),loc='left',pad=12)
    data=readtable('branch')
    for name,col,m,lab in [('ref',blue,'o',L('参考间距','Reference')),('near',orange,'s',L('缩小 0.3%','0.3% smaller')),('end',teal,'^',L('收缩终点','End of sweep'))]:
        pts=[r for r in data if r['key'].startswith(name+'_0_') and r['ias']=='False']
        xx=np.array([float(r['e_target']) for r in pts])
        yy=np.array([float(r['g']) for r in pts])
        cx.plot(xx,yy,'-',c=col,lw=2,marker=m,ms=6,label=lab)
    cx.set(xticks=xx,ylim=(.68,.771),ylabel=L('实测进动率（弧度 / 年）','Measured precession (rad/yr)'),xlabel=L('初态目标偏心率','Target eccentricity'))
    cx.legend(ncol=3,fontsize=9.5,loc='upper center',columnspacing=1,handlelength=1.4)
    dx.set_title(L('D    目标偏心率 0.175 时的 11∶2 角','D    Inner 11:2 angle at target e = 0.175'),loc='left',pad=12)
    for name,col,lab in [('ref_0',blue,L('参考间距','Reference')),('near_0',orange,L('缩小 0.3%','0.3% smaller')),('ref_90',gold,L('双星初相转 90°','Binary phase +90°'))]:
        a=np.load('data/angles/'+name+'_175_wh.npz')
        x=a['t']-1;y=(a['psi']-a['psi'][0])/(2*np.pi)
        dx.plot(x,y,color=col,lw=2.3,label=lab)
    dx.set(xlim=(0,24),ylim=(-7,1.45),xlabel=L('截去首年后经过的时间（年）','Time since year 1 (yr)'),ylabel=L('展开角的变化（圈）','Unwrapped change (turns)'))
    dx.legend(fontsize=9.4,loc='lower left')
    fig.text(.045,.028,L('B 取三条基准轨道，按 15 个采样点的标准差平滑。D 只展示前 24 年。改变间距或相位后重新匹配初态。','B shows baseline runs smoothed with a 15-sample Gaussian width. D shows 24 years only. Initial conditions were re-matched for each configuration.'),fontsize=10,color=steel)
    fig.savefig('figures/diagnosis.'+L('zh','en')+'.png',dpi=144,facecolor='white')
    plt.close(fig)
if __name__=='__main__':
    plot(False)
    if Path('/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc').exists():plot(True)
