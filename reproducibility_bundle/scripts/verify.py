from diff import *
def refresh():
 c=read('citation_verification');assert c.status.eq('verified').all() and c.doi.is_unique
 c.loc[11,['authors','pages','note']]=['Chen JW, Russell RP, Desai T, et al','376-395','GSE163882. Author order and pages from publisher PDF. GEO PMID 35935976 is a different article.']
 c.loc[11,'publisher']='https://www.fortunejournals.com/articles/rna-expression-classifiers-from-a-model-of-breast-epithelial-cell-organization.pdf'
 c.loc[9,'authors']='Metzger Filho O, Stover DG, Asad S, et al'
 save(c,'citation_verification')
 a=read('Table_S1_overlap_audit');q=a[a.cohort.isin(['GSE25066','GSE32646','GSE41998'])]
 assert q.gsm.is_unique and q.cel.is_unique and not a.conflict.any()
 print('audit passed')
 z=read('Table_S4_collinearity_vif')
 for n in [25066,32646,41998,163882,123845]:
  d=cli('s'+str(n)).dropna(subset=['her'])
  for m in ['M19','NNLS','M16']:
   cols=[m,'Imm','Pro']+(['logtil'] if n==123845 else [])
   z.loc[(z.cohort=='GSE'+str(n))&(z.feature==m),'VIF_one_M1_with_Imm_Pro_TIL_if_available']=np.linalg.inv(d[cols].corr())[0,0]
 save(z,'Table_S4_collinearity_vif')
 p=read('predictions');coef=read('coefficients')
 for (case,ref,plus),x in p.groupby(['case','ref','plus']):
  y=x.y.values;prob=x.p.values
  h=read('locked').query('case==@case and ref==@ref').iloc[0]
  key='plus_' if plus else 'base_'
  assert abs((prob[y==1,None]>prob[y==0]).mean()+.5*(prob[y==1,None]==prob[y==0]).mean()-h[key+'auc'])<1e-10
  d=cli('s163882').loc[x.gsm];c=coef.query('case==@case and ref==@ref and plus==@plus').set_index('index')
  intercept=c.loc['const','coef'];c=c.drop('const')
  lp=((d[c.index]-c['mean'])/c.sd)@c.coef+intercept
  assert np.allclose(1/(1+np.exp(-lp)),prob)
 print('all frozen predictions and AUCs verified')
 run()
if __name__=='__main__':refresh()

