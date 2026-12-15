from base import *
def audit():
 allrows=[]
 for n,k in zip(hist,['pathologic_response_pcr_rd|age_years|er_status_ihc|pr_status_ihc|erbb2_status|grade','pathologic response pcr ncr|age|er status ihc|pr status ihc|her2 status fish|histological grade','pcr|age|er|pr|her2stat|','pcr_vs_rd|age|er_status|pr_status|her2 status|bmngrd','pcr or rd|age|er status|pr status|her 2 status|bmn grade']):
  d,x=clinical(n,k)
  if n==25066:d['clinicalHER']=x.her2_status.map({'P':1,'N':0})
  d['cel']=x.supplementary_file.str.split('/').str[-1].str.lower().str.replace(r'^gsm\d+_|\.gz$','',regex=True)
  assert d.cel.str.endswith('.cel').all()
  allrows.append(subtype(d).reset_index())
  f=next(D.glob(f'GSE{n}_series*'))
  with gzip.open(f,'rt') as a:
   for i,line in enumerate(a):
    if line.startswith('!series_matrix_table_begin'):break
  z=pd.read_csv(f,skiprows=i+1,sep='\t',index_col=0,na_values=['null']).iloc[:-1].astype('float32')
  g=pd.read_csv(D/(x.platform_id.iloc[0]+'.annot.gz'),sep='\t',skiprows=next(j for j,l in enumerate(gzip.open(D/(x.platform_id.iloc[0]+'.annot.gz'),'rt',errors='ignore')) if l.startswith('ID\t')),usecols=[0,2],index_col=0,encoding_errors='replace').iloc[:,0].dropna()
  g=g[g.str.fullmatch('[a-zA-Z0-9_.-]+') & ~g.isin(['---','-'])]
  z=z.groupby(g).median().dropna()
  print(n,z.shape,z.min().min(),z.max().max(),len(z.index.intersection(lm().index)),flush=True)
  z.to_pickle(R/f'{n}.pkl')
 a=pd.concat(allrows,ignore_index=True);a['known']=a.y.notna()
 a['keep']=False;a['match']=''
 seen={}
 for i,r in a[a.known].iterrows():
  prev=seen.get(r.gsm,seen.get(r.cel,i))
  a.loc[i,'match']=a.loc[prev,'gsm'];a.loc[i,'keep']=prev==i
  for key in [r.gsm,r.cel]:seen[key]=prev
 a['conflict']=a.known & (a.groupby('match').y.transform('nunique')>1)
 a['complete']=a.keep & a[['er','her']].notna().all(axis=1)
 save(a,'Table_S1_overlap_audit');print(a.groupby('cohort')[['known','keep','conflict','complete']].sum())
 for n in hist:
  t=a[(a.cohort=='GSE'+str(n))&a.complete];print(n,len(t),t.y.sum(),t.age.isna().sum());save(t.set_index('gsm').reset_index(),str(n))
if __name__=='__main__':audit()
