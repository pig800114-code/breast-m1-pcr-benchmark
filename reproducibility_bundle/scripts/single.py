from scores import *
from unpack import unpack
def run():
 root=Path('logs/wu')
 if not (root/'metadata.csv').exists():unpack()
 genes=(root/'count_matrix_genes.tsv').read_text().splitlines();codes=(root/'count_matrix_barcodes.tsv').read_text().splitlines()
 d=pd.read_csv(root/'metadata.csv',index_col=0).loc[codes]
 assert d.index.is_unique
 target=S['M19'];print('missing',set(target)-set(genes),flush=True)
 idx=np.full(len(genes)+1,-1)
 for j,g in enumerate(target):idx[genes.index(g)+1]=j
 count=np.zeros((len(target),len(d)),dtype=np.int32);total=np.zeros(len(d));nnz=0
 with (root/'count_matrix_sparse.mtx').open('rb') as f:
  next(f);nr,nc,entries=map(int,next(f).split())
  while b:=f.read(2**23):
   a=np.fromstring((b+f.readline()).decode('ascii'),dtype=np.int32,sep=' ').reshape(-1,3)
   nnz+=len(a);i=idx[a[:,0]];j=a[:,1]-1;total+=np.bincount(j,a[:,2],minlength=nc);ok=i>=0
   np.add.at(count,(i[ok],j[ok]),a[ok,2])
 assert nnz==entries and np.all(total>0)
 print('library match',np.mean(total==d.nCount_RNA))
 z=np.log1p(count*10000./total).T
 d['group']=d.celltype_major.map({'Myeloid':'Other myeloid','T-cells':'T/NK','B-cells':'B/plasma','Plasmablasts':'B/plasma','CAFs':'CAF/endo','Endothelial':'CAF/endo','Cancer Epithelial':'Malignant'})
 d.loc[d.celltype_minor=='Macrophage','group']='Macrophage'
 d.loc[d.celltype_subset.str.contains('_LAM'),'group']='LAM'
 d['module']=z.mean(1);d['detected']=(z>0).any(1)
 rows=[]
 for h,i in d.groupby('group').indices.items():
  for j,g in enumerate(target):rows.append(dict(group=h,gene=g,n=len(i),fraction=(z[i,j]>0).mean(),mean=z[i,j].mean()))
 save(rows,'single_cell');save(d.groupby(['group','orig.ident']).agg(module=('module','mean'),cells=('module','size')).reset_index(),'module_donor')
 save(d.groupby('group').agg(n=('module','size'),donors=('orig.ident','nunique'),mean=('module','mean'),fraction=('detected','mean'),median=('module','median')).reset_index(),'module')
 check('stage3',R.glob('*.csv'))
if __name__=='__main__':run()
