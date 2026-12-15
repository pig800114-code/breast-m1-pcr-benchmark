import urllib.request as u, re,concurrent.futures as cf,shutil
from pathlib import Path
def get(t):
 url,p=t;p=Path('data')/p
 if p.exists():return
 for i in range(3):
  try:
   with u.urlopen(url,timeout=100) as f,open(str(p)+'.part','wb') as out:
    shutil.copyfileobj(f,out,1024**2)
    if f.length:raise IOError(f.length)
   Path(str(p)+'.part').rename(p);print(p,p.stat().st_size,flush=True);return
  except Exception as e:print(p,e,flush=True)

def download():
 jobs=[]
 for n,files in {163882:['_all.data.tpms_222Samples.csv.gz'],123845:['_exp_tpm_matrix.csv.gz'],164458:['_BrighTNess_RNAseq_log2_Processed_ASTOR.txt.gz'],194040:['_ISPY2ResID_AgilentGeneExp_990_FrshFrzn_meanCol_geneLevel_n988.txt.gz','-GPL20078_series_matrix.txt.gz','-GPL30493_series_matrix.txt.gz'],176078:['_Wu_etal_2021_BRCA_scRNASeq.tar.gz'],25066:[],32646:[],41998:[],20194:[],20271:[]}.items():
  if n not in (194040,176078):files.append('_series_matrix.txt.gz')
  for tail in files:
   d='matrix' if 'series_matrix' in tail else 'suppl';f=f'GSE{n}'+tail
   jobs.append((f'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE{n//1000}nnn/GSE{n}/{d}/'+f,f))
 for n in [96,570,571]:
  f=f'GPL{n}.annot.gz';jobs.append(('https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL'+str(n)+'/annot/'+f,f))
 jobs.append(('https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt','hgnc.tsv'))
 for f in ['data_mrna_seq_v2_rsem.txt','data_clinical_patient.txt','data_clinical_sample.txt']:
  jobs.append(('https://media.githubusercontent.com/media/cBioPortal/datahub/master/public/brca_tcga_pan_can_atlas_2018/'+f,f))
 import csv
 with open('reproducibility_bundle/sources.csv','w',encoding='utf-8',newline='') as out:
  w=csv.writer(out);w.writerow(['source','file']);w.writerows(jobs);w.writerow(['Local LM22 reference, obtain under applicable terms','LM22.rda'])
 with cf.ThreadPoolExecutor(5) as ex:list(ex.map(get,jobs))
 for f in [f for url,f in jobs]+['LM22.rda']:
  if not (Path('data')/f).exists():raise FileNotFoundError(f)
if __name__=='__main__':download()
