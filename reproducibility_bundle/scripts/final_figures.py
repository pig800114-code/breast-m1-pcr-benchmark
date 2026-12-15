from pathlib import Path
import pandas as pd,numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.titleweight':'bold','axes.titlelocation':'left','axes.titlepad':9,'axes.titlecolor':'#163754','axes.labelcolor':'#163754'})
cols=['#234976','#00846f','#bc471c']
def save(n):
 for ext in ['png','pdf']:plt.savefig(f'figures/Figure_{n}_final.{ext}',dpi=300,facecolor='white',bbox_inches='tight',pad_inches=.12)
 plt.close()
a=pd.read_csv('results/calibration.csv');d=pd.read_csv('results/gse163882_recalib_dca.csv')
f,axs=plt.subplots(2,2,figsize=(9,7.7));f.subplots_adjust(wspace=.29,hspace=.42,top=.88,bottom=.12)
lines=[]
for j,mode in enumerate(['locked','updated']):
 ax,b=axs[:,j]
 ax.plot([0,.86],[0,.86],color='#84929e',ls=':',lw=1.1)
 b.axhline(0,c='#84929e',ls=':',lw=1.1)
 for i,(key,c) in enumerate(zip(['C','CI','CIP'],cols)):
  z=d.query('ref==@key and mode==@mode')
  for plus in [0,1]:
   q=a.query('ref==@key and mode==@mode and plus==@plus')
   style=dict(color=c,lw=1.35 if plus else 1.8,ls='-' if plus else (0,(3.4,2.1)))
   h=ax.plot(q.p,q.observed,marker=['o','s','^'][i],mfc=c if plus else 'white',ms=4.4,**style)[0]
   b.plot(z.threshold,z['plus' if plus else 'base'],**style)
   if not j:lines.append(h)
 b.plot(z.threshold,z['all'],color='#596471',lw=1,ls='-.')
 ax.set(xlabel='Mean predicted pCR probability',ylabel='Observed pCR fraction',xlim=(0,.86),ylim=(0,.86))
 b.set(xlabel='pCR probability threshold',ylabel='Net benefit',xlim=(.1,.6),ylim=(-.055,.34));b.xaxis.set_major_formatter(PercentFormatter(1,0))
 for g,k in [(ax,'AB'),(b,'CD')]:
  g.set_title(k[j]+'   '+['Frozen model','Intercept updated'][j]);g.grid(axis='y',alpha=.12)
f.legend(lines,['C','C + M1','CI','CI + M1','CIP','CIP + M1'],ncol=3,loc='upper center',frameon=False,handlelength=4,columnspacing=4)
f.legend([Line2D([],[],c='#84929e',ls=':'),Line2D([],[],c='#596471',ls='-.')],['Ideal calibration (A, B) or act on none (C, D)','Act on all (C, D)'],loc='lower center',ncol=2,frameon=False)
save('4')
s=pd.read_csv('results/Table_S4_collinearity_vif.csv')
f,axes=plt.subplots(2,3,figsize=(11.3,7.4),layout='constrained')
for ax,(co,g) in zip(axes.flat,s.groupby('cohort',sort=False)):
 x=g[g.feature].values;im=ax.imshow(x,vmin=-1,vmax=1,cmap='RdBu_r')
 for i,j in np.ndindex(x.shape):ax.text(j,i,f'{x[i,j]:.2f}',ha='center',va='center',fontsize=8,color='white' if abs(x[i,j])>.6 else '#153751')
 labs=g.feature.replace('til','TIL');ax.set_xticks(range(len(g)),labs,rotation=38);ax.set_yticks(range(len(g)),labs);ax.set_title(co)
ax=axes.flat[-1];p=s.pivot(index='cohort',columns='feature',values='VIF_one_M1_with_Imm_Pro_TIL_if_available').loc[s.cohort.unique(),['NNLS','M19','M16']]
assert p.notna().all().all()
p.plot.barh(ax=ax,width=.78,color=cols);ax.invert_yaxis();ax.set_title('VIF*   /   One M1 feature per model');ax.legend(fontsize=8,ncol=3,loc='upper center',bbox_to_anchor=(.5,-.10),frameon=False);ax.set_ylabel('');ax.grid(axis='x',alpha=.18);ax.set_axisbelow(True)
save('S1')
