from audit import *
import sys,subprocess
if '--reuse-audit' not in sys.argv:
 subprocess.run([sys.executable,'scripts/fetch.py'],check=True);audit()
for n,k,pat in [(163882,'response to nac|age|estrogen receptor status|progesterone receptor status|her2 receptor status|tumor grage','*222Samples*gz'),(123845,'pcr_status|age|er_status_diagnosis|pr_status_diagnosis|her2_status_diagnosis|histological_grade','*exp_tpm*gz'),(164458,'pathologic_complete_response|||||','*Brigh*gz'),(194040,'|||x|her2|','*n988*gz')]:
 d,x=clinical(n,k);z=pd.read_csv(next(D.glob(pat)),sep=',' if n in [163882,123845] else '\t',index_col=0)
 if n==163882:
  g=pd.read_table(D/'hgnc.tsv',usecols=['symbol','ensembl_gene_id']).dropna().drop_duplicates('ensembl_gene_id',keep=False).set_index('ensembl_gene_id').symbol
  z.index=z.index.map(g);d['stage']=num(x['breast cancer stage']);d['cluster']=pd.factorize(x.title.str.split(': ').str[1])[0];d.id=x.title.str.split(':').str[0];d=d[d.stage!=4]
 if n==123845:
  d.y=1-d.y;d['ihc']=x.subtype_ihc;d['til']=num(x.til_density);d['logtil']=np.log1p(d.til);d['error']=(num(x.til_count)*1e6/num(x.tissue_area)-d.til).abs()
  d=d[x.time=='T1'];assert d.error.max()<1e-7 and d.til.notna().all()
 if n==164458:
  d.id=x.title.str.split('_').str[0];d['arm']=x.planned_arm_code;d['node']=x.pretreatment_lymphnode_stage;d['schedule']=x.ac_planned_schedule
  z.index=z.index.str.replace('HLA.','HLA-',regex=False)
 if n==194040:
  d.id=x['patient id'];d.y=num(x.pcr);d.her=num(x.her2);d['hr']=num(x.hr);d['mp']=num(x.mp);d=d[(x.arm=='Paclitaxel')&(d.her==0)]
 d.grade=d.grade.where(d.grade.isin([1,2,3]));subtype(d)
 if n==194040:d['sub']=np.where(d.hr==1,'HR+/HER2-','TNBC')
 if n==164458:d['sub']='TNBC'
 assert d.id.is_unique and d.y.notna().all()
 z=z[d.id].groupby(level=0).median();z.columns=d.index
 print(n,len(d),d.y.sum(),z.shape,d.groupby('sub').y.agg(['size','sum']),len(set(mat(25066).index)&set(z.index)))
 z.to_pickle(R/f'{n}.pkl');save(d.reset_index(),str(n))
check('input',D.iterdir());check('stage1',R.glob('*'))
