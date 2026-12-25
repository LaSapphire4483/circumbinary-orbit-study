import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.ticker import MultipleLocator
plt.rcParams.update({'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False,'axes.grid':True,'grid.color':'#e4eaf2','axes.axisbelow':True,'xtick.major.size':0,'ytick.major.size':0,'font.size':10,'text.color':'#142c42','axes.labelcolor':'#233e55','xtick.color':'#405669','ytick.color':'#405669'})
fig,ax=plt.subplots(2,1,figsize=(9,6.1),sharex=True)
fig.subplots_adjust(left=.105,right=.96,bottom=.16,top=.745,hspace=.38)
fig.text(.055,.928,'4.0 AU    /    The two resonant angles change at different times',fontsize=15,weight='bold')
fig.text(.055,.873,'Exploratory reconstruction of three Codex orbits    •    Angular smoothing scale 0.12 yr',fontsize=10)
for i,col in zip([0,7,15],['#274796','#007d78','#c44a30']):
    a=pd.read_csv(f'angles_{i}_12.csv')
    y=a[(a.yr>20499)&(a.yr<23230)].reset_index()
    for j,angle in enumerate(['psi','theta']):
        ax[j].plot(y.yr/1000,y[angle]-y[angle][0],label=f'Phase {i}',lw=1.45,color=col)
        ax[j].set_ylabel('Change (turns)')
ax[0].set_title('Inner 11:2 angle   ψ',loc='left',fontsize=11,weight='bold')
ax[1].set_title('Outer evection angle   θ',loc='left',fontsize=11,weight='bold')
ax[0].legend(ncol=3,frameon=False,loc='lower right',bbox_to_anchor=(1.03,1.0))
ax[1].set(xlim=(20.5,23.24),xlabel='Time from start of contraction (kyr)')
ax[1].xaxis.set_major_locator(MultipleLocator(.5))
fig.text(.105,.04,'Angles are offset at 20.5 kyr. Curves show timing only. The frozen classification uses the original 501 snapshots.',fontsize=8.8)
fig.savefig('angles.png',dpi=170)
