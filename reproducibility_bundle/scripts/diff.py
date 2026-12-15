from base import *
def read(s):return pd.read_csv(R/(s+'.csv'))
def run():
 rows=[]
 def add(cohort,key,old,new,reason='Original code, split indices and unrounded parameters unavailable.'):
  delta=new-old if pd.notna(old) else np.nan
  if pd.isna(old):reason='Not reported numerically in v4'
  elif abs(delta)<.5*10**(-len(str(old).partition('.')[2])):reason='Agrees at displayed precision'
  rows.append(dict(comparison=cohort,metric=key,v4=old,v5=new,difference=delta,comment=reason))
 t=read('Table_1_clinical_baseline')
 for r,(n,e) in zip(t.itertuples(),[(482,98),(115,27),(253,69),(220,80),(110,42),(482,236),(177,29)]):
  add(r.cohort,'n',n,r.n);add(r.cohort,'pCR',e,r.events)
 for r in read('Table_S2_nested').query("ref=='C' and score=='M19' and cohort.str.startswith('ISPY')",engine='python').itertuples():
  n,e=(83,15) if 'TNBC' in r.cohort else (94,14);add(r.cohort,'n',n,r.n);add(r.cohort,'pCR',e,r.events)
 a=read('Table_S1_overlap_audit')
 for k,v in [('known',1312),('keep',1045)]:add('Historical',k,v,a[k].sum())
 for r in read('meta').query("cohort in ['Common','REML']").itertuples():
  val={('ERHER','NNLS'):1.34,('interaction','NNLS'):1.68,('C','NNLS'):1.33,('CIP','NNLS'):.99,('C','M19'):1.35,('CP','M19'):1.34,('CI','M19'):.98,('CIP','M19'):.90}
  add(r.cohort+' '+r.ref,r.score+' OR',val.get((r.ref,r.score)) if r.cohort=='Common' and r.ref!='interaction' or r.cohort=='REML' and r.ref in ['ERHER','interaction'] else None,r.OR)
 for r in read('Table_2_performance').itertuples():
  old=dict(zip(['base_auc','plus_auc','delta_auc','base_brier','plus_brier','base_citl','plus_citl'],{'C':[.704,.738,.035],'CI':[.741,.740,-.001],'CIP':[.751,.753,.002,.213,.217,.77,.83],'TIL':[.649,.672,.023],'TIL+Imm':[.665,.662,-.004]}.get(r.ref,[])))
  if r.ref=='TIL':old.update(OR=1.84,delta_brier=-.008)
  if r.ref=='IHC':old.update(delta_auc=.031)
  for k in ['base_auc','plus_auc','delta_auc','base_brier','plus_brier','delta_brier','base_citl','plus_citl','base_slope','plus_slope','OR']:
   if pd.notna(getattr(r,k)):add(('GSE163882 ' if r.case=='locked' else 'GSE123845 ')+r.ref,k,old.get(k),getattr(r,k),'Exact cause unresolved. '+('Original panel mapping and rank tie implementation unavailable.' if r.case=='locked' else 'Original folds and bootstrap seeds unavailable. Repeated grouped stratified splits regenerated.'))
 save(rows,'v4_reproduction_diff')
if __name__=='__main__':run()
