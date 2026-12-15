from pathlib import Path
import gzip, csv, re, hashlib
import numpy as np,pandas as pd,pyreadr
D=Path('data');R=Path('results');B=Path('reproducibility_bundle')
hist=[25066,32646,41998,20194,20271]
def save(x,name):
 pd.DataFrame(x).to_csv(R/(name+'.csv'),index=False,encoding='utf-8-sig')
def check(stage,files):
 rows=[]
 for f in sorted(files):
  if f.is_file() and f.suffix!='.part':
   with f.open('rb') as a:rows.append((str(f),f.stat().st_size,hashlib.file_digest(a,'sha256').hexdigest()))
 pd.DataFrame(rows,columns=['file','bytes','sha256']).to_csv(B/(stage+'_checksums.csv'),index=False)
 print(stage,len(rows),flush=True)
def readgeo(f):
 with gzip.open(f,'rt',errors='replace') as a:
  data={}
  for line in a:
   if line.startswith('!series_matrix_table_begin'):break
   if not line.startswith('!Sample_'):continue
   k,*v=next(csv.reader([line],delimiter='\t'))
   if k=='!Sample_characteristics_ch1':
    for i,s in enumerate(v):
     if ': ' in s:
      key,val=s.split(': ',1);data.setdefault(key.lower(),[None]*len(v))[i]=val.strip()
   else:data[k[8:]]=v
  return pd.DataFrame(data).set_index('geo_accession')
def geo(n):return pd.concat([readgeo(f) for f in D.glob(f'GSE{n}*series_matrix*gz')])
def num(x):return pd.to_numeric(x,errors='coerce')
def clinical(n,keys):
 x=geo(n);d=pd.DataFrame(index=x.index)
 for k,key in zip('y age er pr her grade'.split(),keys.split('|')):
  s=x.get(key,pd.Series(index=x.index,dtype=str))
  if k in ['age','grade']:d[k]=num(s)
  else:d[k]=s.str.lower().map(dict(p=1,n=0,positive=1,negative=0,pcr=1,rd=0,ncr=0,yes=1,no=0,**({'1':1,'0':0} if n==123845 else {})))
 d['cohort']='GSE'+str(n);d['platform']=x.platform_id;d['id']=x.title;d.index.name='gsm'
 return d,x
def subtype(d):
 d['sub']=np.select([d.her==1,(d.her==0)&((d.er==1)|(d.pr==1)),(d.her==0)&(d.er==0)&(d.pr==0)],['HER2+','HR+/HER2-','TNBC'],'Unknown');return d
def lm():return next(iter(pyreadr.read_r(str(D/'LM22.rda')).values()))
def mat(n):return pd.read_pickle(R/f'{n}.pkl')
def cli(n):return pd.read_csv(R/f'{n}.csv',index_col=0)
