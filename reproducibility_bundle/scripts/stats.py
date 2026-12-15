from base import *
from scipy.special import expit,logit
from scipy.stats import norm,t,rankdata
from scipy.optimize import minimize_scalar
import statsmodels.api as sm
rng=np.random.default_rng(52026)
def data(n):return cli('s'+str(n))
refs={'C':[],'CP':['Pro'],'CI':['Imm'],'CIP':['Imm','Pro']}
clinical0=['age','er','her']
def assoc(d,c,m='M19',inter=False):
 x=d[c+[m]].astype(float).copy();x[m]=(x[m]-x[m].mean())/x[m].std()
 if inter:x['interaction']=x[m]*x.er
 fit=sm.GLM(d.y,sm.add_constant(x),family=sm.families.Binomial()).fit()
 b,s=fit.params.iloc[-1],fit.bse.iloc[-1]
 return dict(beta=b,se=s,OR=np.exp(b),lo=np.exp(b-1.96*s),hi=np.exp(b+1.96*s),p=fit.pvalues.iloc[-1])
def pool(d):
 b=d.beta.values;s=d.se.values**2;k=len(b)
 def f(v):
  w=1/(s+v);mu=np.average(b,weights=w);q=w@(b-mu)**2
  return np.log(s+v).sum()+np.log(w.sum())+q,mu,w.sum(),q
 v=minimize_scalar(lambda x:f(x)[0],bounds=(0,10),method='bounded',options={'xatol':1e-13}).x
 for name,h in [('Common',0),('REML',v)]:
  _,a,w,q=f(h);se=np.sqrt((max(1,q/(k-1)) if name=='REML' else 1)/w);dist=t(k-1) if name=='REML' else norm;h95=dist.ppf(.975)*se
  yield dict(cohort=name,beta=a,se=se,OR=np.exp(a),lo=np.exp(a-h95),hi=np.exp(a+h95),p=2*dist.sf(abs(a/se)),tau2=h,Q=q)
def weights(y,B):
 W=np.zeros((B+1,len(y)));W[0]=1
 for i in [0,1]:
  j=y==i;n=j.sum();W[1:,j]=rng.multinomial(n,np.ones(n)/n,B)
 return W
def metrics(y,P,W):
 P=np.broadcast_to(P,W.shape);i=P.argsort(axis=1);u=np.take_along_axis(W*y,i,1);v=np.take_along_axis(W*(1-y),i,1)
 auc=(u*v.cumsum(1)).sum(1)/(u.sum(1)*v.sum(1))
 ties=(np.diff(np.take_along_axis(P,i,1),axis=1)==0).any(1)
 if ties.any():
  # weighted Mann-Whitney with half credit for ties
  for j in np.flatnonzero(ties):
   ix=i[j];h=np.r_[0,np.where(np.diff(P[j,ix])!=0)[0]+1];a=np.add.reduceat(u[j],h);b=np.add.reduceat(v[j],h)
   auc[j]=a@(b.cumsum()-.5*b)/a.sum()/b.sum()
 return {'auc':auc,'brier':(W*(P-y)**2).sum(1)/W.sum(1)}
def calibration(y,p,W):
 z=logit(p);res={}
 for name in ['citl','slope']:
  X=np.ones((len(y),1)) if name=='citl' else np.c_[np.ones(len(y)),z];offset=z if name=='citl' else 0
  b=np.zeros((len(W),X.shape[1]))
  for _ in range(25):
   q=expit(b@X.T+offset);H=X.T@((W*q*(1-q))[:,:,None]*X)
   step=np.linalg.solve(H,((W*(y-q))@X)[...,None])[...,0];b+=step
   if abs(step).max()<1e-8:break
  res[name]=b[:,-1]
 return res
def paired(a,b):
 out={}
 for k in a:
  for name,x in [('base_',a[k]),('plus_',b[k]),('delta_',b[k]-a[k])]:
   out[name+k]=x[0]
   if len(x)>1:out[name+k+'_lo'],out[name+k+'_hi']=np.quantile(x[1:],[.025,.975])
 return out
def folds(y,W,k,reps):
 for r in range(reps):
  f=np.zeros(W.shape,int)
  for v in (0,1):
   j=np.flatnonzero(y==v);z=rng.random((len(W),len(j)))+(W[:,j]==0)*2
   f[:,j]=z.argsort(1).argsort(1)%k
  yield f
def cvpred(x,y,W,f,k,pen):
 # Vectorized Newton iterations. In raw coordinates ridge penalty equals lambda times training variance.
 X=np.c_[np.ones(len(y)),x];L=X.shape[1];idx=np.arange(L)
 T=(W[:,None,:]*(f[:,None,:]!=np.arange(k)[None,:,None])).reshape(-1,len(y))
 mean=T@X/T.sum(1)[:,None];var=np.maximum(0,T@(X*X)/T.sum(1)[:,None]-mean**2)
 penalty=pen*var+1e-9;penalty[:,0]=0
 b=np.zeros_like(mean)
 for _ in range(25):
  q=expit(b@X.T);H=X.T@((T*q*(1-q))[:,:,None]*X);H[:,idx,idx]+=penalty
  step=np.linalg.solve(H,((T*(y-q))@X-penalty*b)[...,None])[...,0];b+=step
  if abs(step).max()<1e-7:break
 return expit(np.take_along_axis((b@X.T).reshape(len(W),k,len(y)),f[:,None,:],1)[:,0,:])
def cv(d,c,m='M19',k=10,reps=1,Boot=0,pen=0):
 x=d[c+[m]].values.astype(float);y=d.y.values;W=weights(y,Boot)
 result=[];pred=[]
 for st in range(0,len(W),32):
  w=W[st:st+32];scores=[];preds=[]
  for f in folds(y,w,k,reps):
   pp=[cvpred(a,y,w,f,k,pen) for a in (x[:,:-1],x)];preds.append(pp)
   scores.append([list(metrics(y,p,w).values()) for p in pp])
  result.append(np.mean(scores,0));pred.append(np.mean(preds,0))
 a,b=np.concatenate(result,axis=-1)
 return paired(dict(zip(['auc','brier'],a)),dict(zip(['auc','brier'],b))),np.concatenate(pred,axis=1)[:,0]
def locked(train,d,c):
 X=train[c];s=X.std();mu=X.mean()
 b=sm.GLM(train.y,sm.add_constant((X-mu)/s),family=sm.families.Binomial()).fit().params
 return expit(b.iloc[0]+((d[c]-mu)/s).values@b.iloc[1:].values),pd.DataFrame(dict(coef=b,mean=mu,sd=s)).reset_index()
