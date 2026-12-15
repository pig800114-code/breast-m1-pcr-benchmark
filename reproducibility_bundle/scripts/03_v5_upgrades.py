from stats import *
import sys
from scipy.stats import chi2
from scores import S,score
from statsmodels.duration.hazard_regression import PHReg
def table():
 rows=[];corr=[]
 for n,role,spec in zip(hist[:3]+[163882,123845,164458,194040],['Development','Principal','Principal','Locked','Histology','Trial','Control arm'],['Biopsy, preservation NR','Core, preservation NR','RNAlater biopsy','FFPE','T1 biopsy, preservation NR','Biopsy, preservation NR','Fresh frozen']):
  d=data(n)
  if n==123845:d=d.dropna(subset=['her'])
  q=d.age.quantile([.25,.5,.75]).values
  rows.append(dict(cohort='GSE'+str(n),platform='/'.join(sorted(d.platform.unique())),specimen=spec,role=role,n=len(d),events=d.y.sum(),rate=d.y.mean(),median=q[1],q1=q[0],q3=q[2],ER=d.er.mean(),HER2=d.her.mean(),TNBC=(d['sub']=='TNBC').mean(),grade=d.grade.notna().mean(),er_n=d.er.count(),her_n=d.her.count()))
  if n in [164458,194040]:continue
  cols=['NNLS','M19','M16','Imm','Pro']+(['til'] if n==123845 else [])
  x=d[cols];v=np.diag(np.linalg.inv(x.corr().values))
  for i,k in enumerate(cols):corr.append(dict(cohort='GSE'+str(n),feature=k,VIF=v[i],**x.corr(method='spearman')[k].to_dict()))
 save(rows,'Table_1_clinical_baseline');save(corr,'Table_S4_collinearity_vif')
def strat():
 rows=[];curves=[];cal=[]
 p=pd.read_csv(R/'predictions.csv').query("case=='locked'")
 for ref,g in p.groupby('ref'):
  y=g[g.plus==0].y.values
  for mode in ['locked','updated']:
   pr=[]
   for i in [0,1]:
    a=g[g.plus==i].p.values
    shift=calibration(y,a,np.ones((1,len(a))))['citl'][0] if mode=='updated' else 0.
    a=expit(logit(a)+shift);pr.append(a)
    for j in np.array_split(a.argsort(),5):
     cal.append(dict(mode=mode,ref=ref,plus=i,p=a[j].mean(),observed=y[j].mean(),n=len(j),shift=shift,brier=((y-a)**2).mean()))
   for th in np.arange(10,61)/100:
    nb=[np.mean((a>=th)*(y-(1-y)*th/(1-th))) for a in pr]
    curves.append(dict(ref=ref,mode=mode,threshold=th,base=nb[0],plus=nb[1],gain=nb[1]-nb[0],all=(y.mean()-th)/(1-th),none=0,base_brier=((pr[0]-y)**2).mean(),plus_brier=((pr[1]-y)**2).mean()))
 save(curves,'gse163882_recalib_dca');save(cal,'calibration')
 for source,d in [('Principal',pd.concat([data(n) for n in hist[:3]])),('External',data(163882))]:
  for k in ['M19','Imm']:d[k]=d.groupby('cohort')[k].transform(lambda a:(a-a.mean())/a.std())
  dm=pd.get_dummies(d.cohort,drop_first=True,dtype=float);d=d.join(dm)
  for ref in ['C','CI']:
   c=['age','er']+list(dm)+refs[ref]
   u=pd.get_dummies(d['sub'],drop_first=True,dtype=float)
   x=sm.add_constant(pd.concat([d[c+['M19']],u],axis=1))
   fit=lambda a:sm.GLM(d.y,a,family=sm.families.Binomial()).fit()
   it=chi2.sf(2*(fit(x.join(u.mul(d.M19,axis=0).add_suffix('_interaction'))).llf-fit(x).llf),2)
   if source=='Principal':pred=pd.read_csv(R/'oof.csv').query('ref==@ref').set_index('gsm')
   else:pred=p.query('ref==@ref').pivot(index='gsm',columns='plus',values='p').rename(columns={0:'base',1:'plus'})
   for sub,q in d.groupby('sub'):
    y=q.y.values;W=weights(y,2000);a=paired(*[metrics(y,pred.loc[q.index,h].values,W) for h in ['base','plus']])
    rows.append(dict(source=source,ref=ref,subtype=sub,n=len(q),events=sum(y),interaction_p=it,**assoc(q,[j for j in c if q[j].nunique()>1]),**a))
 save(rows,'Table_S3_subtype_stratification')
def tcga():
 d=pd.read_table(D/'data_clinical_patient.txt',comment='#',index_col=0)
 z=pd.read_table(D/'data_mrna_seq_v2_rsem.txt',index_col=0).drop(columns='Entrez_Gene_Id')
 z=z.loc[:,z.columns.str.endswith('-01')];z.columns=z.columns.str[:12]
 z=z.groupby(level=0).median();z=z.loc[z.index.intersection(mat(25066).index)].dropna();assert z.columns.is_unique
 d=d.loc[d.index.intersection(z.columns)].copy();d['cohort']='TCGA'
 print('missing TCGA',set(S['M19'])-set(z.index))
 score(z,d,True,True)
 d['stage']=d.AJCC_PATHOLOGIC_TUMOR_STAGE.str.extract(r'STAGE (IV|III|II|I)',flags=re.I)[0].str.upper().map({'I':1,'II':2,'III':3,'IV':4})
 out=[]
 for e in ['OS','DFS']:
  d['time']=num(d[e+'_MONTHS']);d['event']=num(d[e+'_STATUS'].str[0])
  for m in ['M19','NNLS']:
   for c in [[],['AGE','stage']]:
    q=d[d.time>0].dropna(subset=['event',m]+c);x=q[[m]+c];x=(x-x.mean())/x.std()
    fit=PHReg(q.time,x,status=q.event,ties='efron').fit()
    out.append(dict(endpoint=e,score=m,adjustment='age + stage' if c else 'none',n=len(q),events=q.event.sum(),HR=np.exp(fit.params[0]),lo=np.exp(fit.conf_int()[0,0]),hi=np.exp(fit.conf_int()[0,1]),p=fit.pvalues[0]))
 save(out,'Table_S5_survival')
if __name__=='__main__':
 table();strat();tcga()
 if '--bulk' not in sys.argv:
  from single import run
  run()
 check('stage3',R.glob('*.csv'))
