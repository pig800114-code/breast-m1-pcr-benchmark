from diff import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
import sys
F=Path('figures');navy='#153751';teal='#007D78';red='#BE532F';gray='#607482'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.labelcolor':navy,'axes.titlecolor':navy,'text.color':navy,'axes.titleweight':'bold','axes.titlesize':11,'axes.titlelocation':'left','axes.titlepad':12})
def finish(name):
 f=plt.gcf()
 for ext in ['png','pdf']:f.savefig(F/('Figure_'+str(name)+'.'+ext),dpi=300,bbox_inches='tight',pad_inches=.18,facecolor='white')
 plt.close()
def forest(ax,d,labs,title,k='OR'):
 delta=k=='delta_auc';lo,hi=('delta_auc_lo','delta_auc_hi') if delta else ('lo','hi')
 x=d[k].values;a=d[lo].values;b=d[hi].values
 if not delta:ax.set_xscale('log')
 ax.axvline(0 if delta else 1,color='#93A8B3',ls='--',lw=1)
 for i,(l,y,u,label) in enumerate(zip(a,x,b,labs)):
  color=teal if i%2==0 else navy
  if label.startswith(('Common','REML')):ax.add_patch(Polygon([(l,i),(y,i-.24),(u,i),(y,i+.24)],color=red))
  else:ax.plot([l,u],[i,i],color=color,lw=1.6);ax.plot(y,i,'o',color=color,ms=5)
  fmt=lambda z:f'{z:+.3f}' if delta else f'{z:.2f}'
  ax.text(1.04,i,f'{fmt(y)}  ({fmt(l)}, {fmt(u)})',transform=ax.get_yaxis_transform(),va='center',fontsize=8.5)
 ax.set_yticks(range(len(x)),labs);ax.set_ylim(len(x)-.45,-.62);ax.set_title(title)
 if not delta:
  ticks=[v for v in [.1,.2,.3,.5,.7,1,1.5,2,3,5,8,12,20] if a.min()*.9<v<b.max()*1.1]
  ax.set_xticks(ticks,[str(v) for v in ticks]);ax.minorticks_off()
 ax.set_xlabel({'OR':'Odds ratio','HR':'Hazard ratio','delta_auc':'Change in AUC'}[k]+' (95% CI)');ax.tick_params(axis='y',length=0)
def stack(h=7):
 f,ax=plt.subplots(2,1,figsize=(8,h));f.subplots_adjust(left=.29,right=.68,hspace=.63);return ax
def main():
 t=read('Table_1_clinical_baseline');a=read('Table_S1_overlap_audit')
 f,ax=plt.subplots(figsize=(9,5.7));ax.axis('off');ax.set_xlim(0,1);ax.set_ylim(0,1)
 def box(x,y,label,col=navy):
  ax.text(x,y,label,ha='center',va='center',fontsize=9.3,color=col,linespacing=1.45,bbox=dict(boxstyle='round,pad=.6',fc='#F0F6F7',ec=col,lw=.9))
 def arrow(x,y,u,v):ax.annotate('',(u,v),(x,y),arrowprops=dict(arrowstyle='->',color=gray))
 ax.text(.02,.96,'A   Historical microarray audit',weight='bold',fontsize=12)
 box(.18,.78,f'GSE25066 / 32646 / 41998\nGSE20194 / 20271\n{a.known.sum():,} known outcomes')
 box(.5,.78,f'{a.keep.sum():,} retained by priority\n{a.known.sum()-a.keep.sum()} repeated arrays removed')
 box(.83,.78,f'Principal series · {t.n[:3].sum()} complete\n{int(t.events[:3].sum())} pCR\n{a.keep.sum()-t.n[:3].sum()} outside main analysis',teal)
 arrow(.33,.78,.36,.78);arrow(.65,.78,.69,.78)
 ax.text(.02,.56,'B   Independent analysis roles',weight='bold',fontsize=12)
 for i,r in enumerate(t.iloc[3:].itertuples()):
  box(.13+.245*i,.39,f'{r.cohort}\n{r.role}\n{int(r.events)} pCR / {r.n}',teal)
 ax.text(.02,.2,'C   Biological context',weight='bold',fontsize=12)
 box(.28,.085,'TCGA-BRCA  ·  OS and DFS');box(.73,.085,'GSE176078  ·  cell compartments')
 finish(1)
 m=read('meta');q=m.query("ref=='ERHER' and score=='NNLS'")
 f,ax=plt.subplots(figsize=(8,3.3));f.subplots_adjust(left=.31,right=.7)
 forest(ax,q,[f'{r.cohort}  ({int(r.events)}/{r.n})' if i<3 else ['Common effect','REML / mHKSJ'][i-3] for i,r in enumerate(q.itertuples())],'NNLS M1 adjusted for ER and HER2');finish(2)
 q=m.query("cohort=='Common' and ref in ['C','CP','CI','CIP']").sort_values(['score','ref'])
 a,b=stack(8.2);forest(a,q,q.score+'  /  '+q.ref,'A   Principal cohorts')
 d=read('locked').query("case in ['locked','M16']");forest(b,d,d['case'].replace('locked','M19')+'  /  '+d.ref,'B   Locked evaluation','delta_auc');finish(3)
 cal=read('calibration');nb=read('gse163882_recalib_dca')
 f,axs=plt.subplots(2,2,figsize=(9,7.4),layout='constrained')
 for j,mode in enumerate(['locked','updated']):
  a,b=axs[:,j];a.plot([0,1],[0,1],ls=':',color=gray);b.axhline(0,ls=':',color=gray)
  for ref,col in [('C',navy),('CI',teal),('CIP',red)]:
   g=nb.query('mode==@mode and ref==@ref')
   for i,name in enumerate(['base','plus']):
    z=cal.query('mode==@mode and ref==@ref and plus==@i');style='-' if i else '--';lab=ref+(' + M1' if i else '')
    a.plot(z.p,z.observed,style,marker='o',ms=3,c=col,label=lab);b.plot(g.threshold,g[name],style,c=col,label=lab)
  b.plot(g.threshold,g['all'],color=gray,lw=1,label='All');b.set_ylim(-.055,.36);b.set(xlabel='pCR threshold',ylabel='Net benefit');a.set(xlabel='Mean predicted probability',ylabel='Observed pCR fraction')
  for ax,L in [(a,'AB'),(b,'CD')]:
   ax.set_title(L[j]+'   '+['Frozen predictions','Intercept updated'][j]);ax.legend(frameon=False,fontsize=7,ncol=2,loc='upper left' if ax==a else 'upper right')
 finish(4)
 d=read('til');a,b=stack(5.7);forest(a,d,d.ref,'A   Adjusted association');forest(b,d,d.ref,'B   Repeated cross-validation','delta_auc');finish(5)
 d=read('Table_S4_collinearity_vif');f,axes=plt.subplots(2,3,figsize=(11,7.3),layout='constrained')
 for ax,(co,g) in zip(axes.flat,d.groupby('cohort',sort=False)):
  x=g[g.feature].values;im=ax.imshow(x,vmin=-1,vmax=1,cmap='RdBu_r')
  for i,j in np.ndindex(x.shape):ax.text(j,i,f'{x[i,j]:.2f}',ha='center',va='center',fontsize=7,color='white' if abs(x[i,j])>.6 else navy)
  ax.set_xticks(range(len(g)),g.feature,rotation=40);ax.set_yticks(range(len(g)),g.feature);ax.set_title(co)
 ax=axes.flat[-1];p=d.pivot(index='cohort',columns='feature',values='VIF');p.plot.barh(ax=ax,logx=True,width=.8);ax.set_title('VIF · log scale');ax.legend(fontsize=7,ncol=3,loc='upper center',bbox_to_anchor=(.5,-.12));ax.set_ylabel('');finish('S1')
 d=read('Table_S2_nested').query("score=='M19' and cohort not in ['GSE25066','GSE32646','GSE41998']")
 f,ax=plt.subplots(figsize=(9,5.2));f.subplots_adjust(left=.3,right=.7);forest(ax,d,d.cohort.str.replace('GSE164458','BrighTNess')+'  /  '+d.ref,'Trial benchmarks');finish('S2')
 d=read('Table_S3_subtype_stratification');a,b=stack(9);labs=d.source+' / '+d.ref+' / '+d.subtype;forest(a,d,labs,'A   Subtype associations');forest(b,d,labs,'B   Fixed predictions','delta_auc');finish('S3')
 d=read('Table_S5_survival');f,ax=plt.subplots(figsize=(8.5,4));f.subplots_adjust(left=.33,right=.69);forest(ax,d,d.endpoint+' / '+d.score+' / '+d.adjustment,'TCGA-BRCA survival','HR');finish('S4')
def cells():
 d=read('single_cell');groups=d.group.unique();genes=d.gene.unique();f,(a,b)=plt.subplots(2,1,figsize=(10,6.5),height_ratios=[2,1],layout='constrained')
 z=a.scatter(pd.Categorical(d.gene,genes).codes,pd.Categorical(d.group,groups).codes,s=2+200*d.fraction,c=d['mean'],cmap='viridis')
 a.set_xticks(range(len(genes)),genes,rotation=60,ha='right');a.set_yticks(range(len(groups)),groups);a.set_title('A   Gene detection (area) and mean expression (colour)');a.margins(y=.13)
 f.colorbar(z,ax=a,label='Mean log expression',shrink=.75)
 x=read('module_donor')
 for j,g in enumerate(groups):
  y=x[x.group==g].module.to_numpy();b.scatter(j+np.linspace(-.13,.13,len(y)),y,color=teal,s=10,alpha=.6);b.plot([j-.22,j+.22],[np.median(y)]*2,color=red)
 b.set_xticks(range(len(groups)),groups,fontsize=8);b.set_title('B   Donor means and compartment medians');b.set_ylabel('Module mean');finish('S5')
if __name__=='__main__':
 main()
 if '--bulk' not in sys.argv:cells()
 check('figures',F.glob('*'))
