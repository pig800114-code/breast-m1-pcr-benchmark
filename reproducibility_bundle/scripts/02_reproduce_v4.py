from stats import *
import subprocess,sys,shutil
def main():
 if '--cached' not in sys.argv:
  from scores import prep
  prep();subprocess.run([sys.executable,'scripts/til.py'],check=True)
 meta=[];nested=[];pred=[];extra=[]
 for n in hist+[164458,194040]:
  d=data(n);c=clinical0
  if n in hist:
   for m in ['NNLS','M19']:
    for inter in [False,True]:
     a=dict(cohort=d.cohort.iloc[0],ref='interaction' if inter else 'ERHER',score=m,n=len(d),events=d.y.sum(),**assoc(d,['er','her'],m,inter))
     extra.append(a)
     if n in hist[:3]:meta.append(a)
   if n==25066:
    q=d.dropna(subset=['clinicalHER']);extra.append(dict(cohort='clinicalHER',ref='clinicalHER',score='NNLS',n=len(q),events=q.y.sum(),**assoc(q,['er','clinicalHER'],'NNLS')))
   if n in hist[1:3]:
    for cols in [['er','her'],['er','her','NNLS']]:
     p,_=locked(data(25066),d,cols);extra.append(dict(cohort=str(n),ref='transport',score=cols[-1],n=len(d),events=d.y.sum(),**{k:v[0] for k,v in metrics(d.y.values,p,np.ones((1,len(d)))).items()}))
   if n in hist[3:]:continue
  if n==164458:
   dm=pd.get_dummies(d[['arm','node','schedule']],drop_first=True,dtype=float);d=d.join(dm);c=list(dm)
  if n==194040:c=['mp']
  for label,q in (d.groupby('sub') if n==194040 else [(d.cohort.iloc[0],d)]):
   if n==194040:label='ISPY '+label
   for name,v in refs.items():
    for m in ['NNLS','M19','M16']:
     rng.bit_generator.state=np.random.default_rng(n).bit_generator.state
     a=dict(cohort=label,ref=name,score=m,n=len(q),events=q.y.sum(),covars='+'.join(c+v),**assoc(q,c+v,m))
     if n in hist:meta.append(a)
     val,p=cv(q,c+v,m)
     nested.append(dict(**a,**val))
     if n in hist and m=='M19':pred.append(pd.DataFrame(dict(gsm=q.index,ref=name,base=p[0],plus=p[1])))
 save(nested,'Table_S2_nested');save(extra,'secondary');save(pd.concat(pred),'oof')
 for (name,m),q in pd.DataFrame(meta).groupby(['ref','score']):
  for r in pool(q):meta.append(dict(ref=name,score=m,n=q.n.sum(),events=q.events.sum(),**r))
 save(meta,'meta')
 subprocess.run([shutil.which('Rscript') or 'D:/Bioinfo/software/R/R-4.6.1/bin/Rscript.exe','scripts/02b_meta_reml.R'],check=True)
 a=pd.DataFrame(meta);b=pd.read_csv(R/'R_check.csv').merge(a[a.cohort=='REML'],on=['ref','score'])
 for k in ['OR','lo','hi','tau2']:assert np.allclose(b[k+'_x'],b[k+'_y'],atol=1e-6)
 assert np.allclose(b.common,b[['ref','score']].merge(a[a.cohort=='Common'],on=['ref','score']).OR)
 rows=[];coefs=[];pred=[]
 for case in ['locked','grade','known_stage','M16','unique_suffix']:
  tr=data('train');d=data(163882);c=clinical0.copy();m='M16' if case=='M16' else 'M19'
  if case=='grade':c+=['grade'];tr=tr.dropna(subset=c);d=d.dropna(subset=c)
  if case=='known_stage':d=d.dropna(subset=['stage'])
  if case=='unique_suffix':d=d.drop_duplicates('cluster')
  y=d.y.values;W=weights(y,2000)
  for name,v in refs.items():
   ab=[]
   for plus in [0,1]:
    p,coef=locked(tr,d,c+v+[m]*plus)
    coefs.append(coef.assign(case=case,ref=name,plus=plus))
    pred.append(pd.DataFrame(dict(gsm=d.index,y=y,case=case,ref=name,plus=plus,p=p)))
    ab.append(dict(**metrics(y,p,W),**calibration(y,p,W)))
   rows.append(dict(case=case,ref=name,n=len(d),events=sum(y),training=len(tr),**paired(*ab)))
 save(pd.concat(coefs),'coefficients');save(pd.concat(pred),'predictions');save(rows,'locked')
 save(pd.concat([pd.DataFrame(rows[:4]),pd.read_csv(R/'til.csv').assign(case='repeated CV')]),'Table_2_performance')
 check('stage2',R.glob('*.csv'))
if __name__=='__main__':main()
