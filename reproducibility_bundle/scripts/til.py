from stats import *
def run():
 d=data(123845);d=d.join(pd.get_dummies(d.ihc,drop_first=True,dtype=float));rows=[]
 for label,c in [('TIL',clinical0+['logtil']),('TIL+Imm',clinical0+['logtil','Imm']),('IHC',['age','logtil']+list(pd.get_dummies(d.ihc,drop_first=True).columns))]:
  q=d.dropna(subset=c);B=800 if label=='TIL' else 250
  point,_=cv(q,c,k=5,reps=20,pen=.5)
  ci,_=cv(q,c,k=5,reps=5,Boot=B,pen=.5);ci.update(point)
  rows.append(dict(ref=label,n=len(q),events=q.y.sum(),boot=B,**assoc(q,c),**ci));save(rows,'til');print(label,point,flush=True)
if __name__=='__main__':run()
