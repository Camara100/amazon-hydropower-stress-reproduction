import numpy as np
def check(ok,msg):
 if not ok:raise ValueError(msg)
import calendar
from scipy.stats import t
def gradients(a,data):
 i=a['id'];u=a['plant'];p=int(a['p']);k=int(a['k'])
 coef=[x for x in data('P04')if x['id']==i];b=np.array([float(r['beta'])for r in coef]);tt=[x['term']for x in coef]
 m=[x['month']for x in data('P02') if x['plant']==u and x['series']=='G']
 s={v:np.array([float(x['value'])for x in data('P02') if x['plant']==u and x['series']==v])for v in {r['series']for r in data('P02')if r['plant']==u}}
 start=np.array([m.index(r['start'])for r in data('P06')if r['id']==i])
 check(np.array_equal(start,np.arange(47,95)),i)
 ix=start[:,None]+np.arange(12);hours=np.array([24*calendar.monthrange(*map(int,x.split('-')))[1]for x in m])[ix]
 X=np.zeros((48,12,k));X[:,:,0]=1;g=s['G'];dif=a['y']=='D'
 y=np.r_[np.nan,np.diff(g)] if dif else g
 # Solve triangular recurrence at the single archived coefficient vector.
 C=np.eye(12)
 for l in range(1,p+1):
  X[:,:l,l]=y[ix[:,:l]-l]
  C-=b[l]*np.eye(12,k=-l)
 T=np.linalg.solve(C,np.eye(12));G=np.cumsum(T,axis=0)if dif else T
 blocks=[x.split(':')for x in a['orders'].split(';')]
 for v,z,q in blocks:
  x=np.r_[np.nan,np.diff(s[v])]if z=='D'else s[v]
  for l in range(int(q)+1):X[:,:,tt.index(f'{v}_L{l}')]=x[ix-l]
 for v in filter(None,a['controls'].split(';')):X[:,:,tt.index(v)]=s[v][ix]
 def at(B):
  U=B.copy();y0=(B@b)@T.T
  for l in range(1,p+1):U[:,l:,l]=y0[:,:-l]
  return (B@b)@G.T,np.einsum('ij,ajk->aik',G,U)
 base,J0=at(X);weights=hours*np.exp(base+(g[start-1,None]if dif else 0))
 for r in data('P05'):
  if len(blocks)==2 and (float(r['P359001'])or float(r['P560002'])):continue
  d=int(r['duration'][1:]);Z=X.copy()
  for v,z,q in blocks:
   dx=np.zeros((48,12));amp=float(r[v])
   if v=='TC':dx[:,:d]=amp
   else:
    level={(x['month']):float(x['value'])for x in data('P03')if x['plant']==u and x['variable']==v}
    vals=np.array([level[mm]for mm in m])[ix[:,:d]];dx[:,:d]=np.where(vals==0,0,np.log1p(amp))
   if z=='D':dx=np.diff(dx,axis=1,prepend=0)
   for l in range(int(q)+1):Z[:,l:,tt.index(f'{v}_L{l}')]+=dx[:,:12-l]
  log1,J1=at(Z);ratio=np.exp(log1-base)
  for h in (1,3,6,12):
   ss=weights[:,:h]*ratio[:,:h];bb=weights[:,:h]
   w1=ss/ss.sum(1,keepdims=True);w0=bb/bb.sum(1,keepdims=True)
   q0=ss.sum(1)/bb.sum(1)
   D=np.einsum('ij,ijk->ik',w1,J1[:,:h])-np.einsum('ij,ijk->ik',w0,J0[:,:h])
   yield (i,r['case'],r['duration'],h),tt,np.average(J1[:,h-1]-J0[:,h-1],axis=0,weights=ratio[:,h-1]),np.average(D,axis=0,weights=q0)
def delta_prepare(J,V,df):
 var=J@V@J
 check(np.isfinite(var)and var>=-1e-14,'quadratic form')
 return float(max(0,var)),float(t.ppf(.975,df))

def calculate(data,rows):
 matrices={};forms=[];G=[]
 for a in data('P01'):
  i=a['id'];terms=[r['term'] for r in data('P04') if r['id']==i]
  for kind in ('HC1','HAC4'):
   sub=[r for r in rows if r[:2]==[i,kind]]
   v={(s,t):float(x) for _,_,s,t,x in sub}
   check(len(v)==len(sub)==len(terms)**2,i)
   M=np.array([[v[s,t] for t in terms]for s in terms])
   check(np.isfinite(M).all() and np.max(abs(M-M.T))<1e-8,i)
   V=(M+M.T)/2;np.linalg.cholesky(V);matrices[kind]=V
  for (_,c,d,h),terms,J,K in gradients(a,data):
   for metric,j in zip('IA',(J,K)):
    for term,val in zip(terms,j):G.append([i,c,d,h,metric,term,float(val)])
    for kind,V in matrices.items():
     forms.append([i,kind,c,d,h,metric,*delta_prepare(j,V,int(a['df']))])
 check(len(forms)==4416 and len(G)==20568,'grid')
 return G,forms
