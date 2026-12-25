"""Rebuild the two figures from tables and saved paths. No dynamical solver needed."""
import numpy as np, pandas as pd
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
plt.rcParams.update({'font.size':10,'text.color':'#182A43','axes.labelcolor':'#182A43','xtick.color':'#384C64','ytick.color':'#384C64','axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False,'axes.grid':True,'axes.axisbelow':True,'grid.color':'#e3e9ef','grid.linewidth':.8,'xtick.major.size':0,'ytick.major.size':0,'axes.titleweight':'bold','axes.titlepad':9})
navy='#224780';red='#C44A30';green='#007F79';gray='#758292'
v=Path('V1')
data=np.load(v/'angles.npz')
s=pd.read_csv(v/'scored.csv')
fig,ax=plt.subplots(2,1,figsize=(9,6.65))
fig.subplots_adjust(top=.78,bottom=.12,left=.12,right=.96,hspace=.55)
fig.text(.065,.94,'4.0 AU    /    A similar endpoint can hide a different orbit',weight='bold',fontsize=16)
fig.text(.065,.89,'Phase 0    •    Time from the start of binary contraction    •    Full duration 23,245 yr',color='#445876')
for tag,col,lab in [('M0',gray,'M0    1D model'),('M2',green,'M2    2D model'),('M4',red,'M4    Direct orbit')]:
    t,e,theta,b=data[tag+'_00']
    ax[0].plot(t/1000,e,color=col,lw=1.1 if tag=='M4' else 1.7,label=lab,alpha=.88,zorder=3 if tag=='M2' else 2)
    if tag!='M0':
        late=t>=13000
        ax[1].plot(t[late]/1000,(theta[late]-theta[late][0])/(2*np.pi),lw=1.3,color=col)
ax[0].legend(frameon=False,loc='lower left',bbox_to_anchor=(-.02,1),ncol=3,columnspacing=2.5)
ax[0].set(ylabel='Eccentricity',xlim=(0,23.3),ylim=(0,.76),xlabel='Time (kyr)')
ax[1].set_title('Resonant angle since 13 kyr, sampled and unwrapped',loc='left',fontsize=11)
ax[1].set(ylabel='Change (turns)',xlabel='Time (kyr)',xlim=(13,23.3))
fig.text(.12,.024,'M4 uses osculating elements at 1,501 snapshots. The bottom panel omits M0. The display interval differs from the scoring window.',fontsize=8,color='#495E76')
fig.savefig(v/'trajectory.png',dpi=180)
plt.close(fig)
a=pd.read_csv('outputs/matches.csv').merge(pd.read_csv('outputs/rates.csv'),on='name')
a=a[(a.e==.225)&(a.points==801)&(a.method=='IAS15')]
modes=['original','time','rate','both']
fig,ax=plt.subplots(1,2,figsize=(9.4,4.45))
fig.subplots_adjust(top=.7,left=.2,right=.963,bottom=.17,wspace=.26)
fig.text(.06,.91,'4.3 AU    /    Which part of the initial fit selects the orbit?',fontsize=15,weight='bold')
fig.text(.06,.843,'No external companion during calibration    •    Nominal e = 0.225    •    Two starting guesses per fit',color='#445876')
for idx,(k,lab) in enumerate([('vx','Initial radial speed (AU/yr)'),('g','Precession rate (rad/yr)')]):
    L=[]
    for j,mode in enumerate(modes):
        f=a[a['mode']==mode].set_index('seed')
        X=f.loc['Neon',k];Y=f.loc['Codex',k]
        ax[idx].plot([X,Y],[j,j],lw=2,color='#adbdcc')
        l=ax[idx].scatter(X,j,s=110,facecolors='white',edgecolors=navy,lw=2,zorder=4)
        r=ax[idx].scatter(Y,j,s=32,color=red,zorder=5)
    ax[idx].set_title(lab,fontsize=11)
    ax[idx].set_yticks(range(4),['Original','Window only','Rate only','Both'] if not idx else ['']*4)
    ax[idx].set_ylim(3.45,-.45)
    ax[idx].margins(x=.10)
    ax[idx].xaxis.set_major_locator(MaxNLocator(5))
fig.legend([l,r],['Neon start from Stage 1','Codex start from Stage 1'],loc='lower center',frameon=False,ncol=2,bbox_to_anchor=(.57,.001))
fig.savefig('outputs/matching.png',dpi=180)
