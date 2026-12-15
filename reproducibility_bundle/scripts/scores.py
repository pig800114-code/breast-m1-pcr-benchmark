from base import *
from scipy.optimize import nnls
M='CD80 CD86 NOS2 IRF5 TNF IL1B IL6 IL12A IL12B CXCL9 CXCL10 CXCL11 SOCS3 FCGR1A CD40 HLA-DRA IDO1 GBP1 GBP5 STAT1'.split()
I='CCL5 CXCL9 CXCL13 CD80 CR2 CD8A IGKC IDO1 PDCD1 CD274 CTLA4 FOXP3'.split()
P='BIRC5 CCNB1 CDC20 CEP55 MKI67 NDC80 NUF2 PTTG1 RRM2 TYMS UBE2C'.split()
panels={'M19':M,'M16':[g for g in M if g not in I],'Imm':I,'Pro':P}
S={k:[g for g in v if g not in ('GBP5','IGKC','CD274','NUF2')] for k,v in panels.items()}
def score(z,d,rank=False,linear=False):
 z=z[d.index].astype(float);r=z.rank();N=r.count()
 for key,genes in S.items():
  g=z.index.intersection(genes);a=r.loc[g];w=a**.25
  d[key]=((w*a).sum()/w.sum()-(N*(N+1)/2-a.sum())/(N-len(g)))/N if rank or key.startswith('M') else z.loc[g].mean()
 L=lm();l=L.index.intersection(z.index);l=l[~z.loc[l].isna().any(axis=1)]
 def fit(y):
  b=nnls(L.loc[l].values,y)[0];return b[L.columns.get_loc('Macrophages M1')]/b.sum()
 d['NNLS']=[fit(y) for y in (z.loc[l].values if linear else np.exp2(z.loc[l].values)).T]
 print(d.cohort.iloc[0],len(d),len(z),len(l),d.M19.corr(d.Imm,method='spearman'),flush=True)
 return d
def prep():
 base=mat(25066).index
 sets={n:mat(n).index for n in hist+[163882,123845,164458,194040]}
 common=base.intersection(sets[32646]).intersection(sets[41998])
 rows=[]
 for k,v in dict(panels,NNLS=list(lm().index)).items():
  for g in v:rows.append(dict(panel=k,gene=g,included=g in (common if k=='NNLS' else S[k]),**{str(n):g in idx for n,idx in sets.items()}))
 save(rows,'Table_S0_gene_signatures')
 for n in sets:
  z=mat(n);d=cli(n);bg=common if n in hist else base.intersection(z.index)
  if n==194040:d=d.loc[~z.loc[z.index.intersection(sum(S.values(),[]))].isna().any()]
  score(z.loc[bg],d,n in [163882,123845],n in [163882,123845,20271]).to_csv(R/f's{n}.csv')
  if n==163882:score(mat(25066).loc[bg],cli(25066),True).to_csv(R/'strain.csv')
if __name__=='__main__':prep()
