"""Quarterly calculations conditional on fixed coefficients, no fitting."""
import csv,calendar
import numpy as np
from scipy import stats
def ck(ok,msg):
 if not ok: raise ValueError(msg)
def run(meta,data,output):
 def read(name):
  with (data/(name+'.csv')).open() as f:return list(csv.reader(f))
 def unique(rows):
  rows=list(rows);d=dict(rows);ck(len(d)==len(rows),'duplicate');return d
 mo=unique(((u,int(y),int(m)),(int(q),float(g))) for u,y,m,q,g in read('months'))
 ip=unique(((int(y),int(m)),float(p))for y,m,p in read('index'))
 co=unique(((i,'OLS',t),[float(b)])for i,t,b in read('beta'))
 panel={};design={};model=[]
 def ci(est,se,df):
  st=est/se
  return np.r_[est,se,st,2*stats.t.sf(abs(st),df),est+se*stats.t.ppf([.025,.975,.05,.95],df)]
 P={}
 def emit(k,*vals):
  k=tuple(map(str,k));ck(k not in P,k);P[k]=np.array(vals,float)
 for version,u,yr,qr,r,c,a in read('nom'):
   y,q=int(yr),int(qr)
   ms=range(3*q-2,3*q+1);hours=0;g=0
   for j in ms:
    m=mo[u,y,j];h=24*calendar.monthrange(y,j)[1];energy=m[1]*h
    ck(m[0]==q,'quarter')
    hours+=h;g+=energy
   ix=np.array([ip[y,j]for j in ms]);f=ip[2024,12]/ix
   fac=ip[2024,12]/ix.mean();rol=float(r);ec=float(c)+float(a or 0);mp=rol+ec
   orig=np.array([rol,ec,mp]);real=orig*fac
   panel[version,u,y,q]=[g,g/hours,*orig,*real,rol*f[-1],rol*f.mean()]
   emit(('panel',version,u,y,q),hours,g,fac,*real)
 ck(len(panel)==140,'panel')
 for i,s,u,out,route,mod,support,num in read('spec'):
  n=int(num)
  ck(not(u=='BM'and out=='ROL_PUB'),'scope')
  ver='FIN_REAP'if s in ('S2','S3')else 'FIN_CONT'
  dates=sorted((y,q)for v,a,y,q in panel if a==u and v==ver and(s!='S7'or y>=2020))
  ar=np.array([panel[ver,u,y,q]for y,q in dates])
  G=np.log(ar[:,int(s=='S6')]);col={'S1':2,'S3':2,'S4':8,'S5':9}.get(s,5)
  Y={'EC_LIQ':ar[:,6]/1000,'MPC':np.log(ar[:,7]),'ROL_PUB':np.log(ar[:,col])}[out]
  if route=='Delta':G=np.r_[np.nan,np.diff(G)];Y=np.r_[np.nan,np.diff(Y)]
  ix=np.arange(len(dates)-n,len(dates));y=Y[ix];ts=[dates[j]for j in ix]
  X={'Const':np.ones(n)}
  for j in [2,3,4]:X['T'+str(j)]=[t[1]==j for t in ts]
  if mod!='M1':X['G0']=G[ix]
  if mod in ['M1','M3','M4']:X['G1']=G[ix-1]
  if mod in ['M2','M4']:X['Y1']=Y[ix-1]
  if s=='S8':X['Regime']=[t[0]>=2023 for t in ts]
  b=np.array([co[i,'OLS',t][0]for t in X]);names=list(X);x=np.column_stack(list(X.values()))
  k=len(names);df=n-k
  ck(len(names)==k and n-k==df and np.linalg.matrix_rank(x)==k,i)
  design[i]=(ts,x,y,names)
  e=y-x@b;ss=e@e;Q,T=np.linalg.qr(x);B=np.linalg.inv(T)@np.linalg.inv(T).T;h=(Q**2).sum(1)
  for j,t in enumerate(ts):emit(('res',i,*t),y[j],e[j],h[j])
  for method in ['OLS','HC1','HC3','HAC1','HAC2','HAC4']:
   scores=x*e[:,None]
   if method=='OLS':V=ss/df*B
   else:
    if method=='HC3':scores=scores/(1-h[:,None]);H=scores.T@scores
    else:
     K=np.eye(n)
     if method.startswith('HAC'):
      l=int(method[-1]);K=np.maximum(1-abs(ix[:,None]-ix[None,:])/(l+1),0)
     H=scores.T@K@scores*n/df
    V=B@H@B
   for term in names+(['Sum']if 'G0'in names and 'G1'in names else []):
    z=np.array([float(t==term or (term=='Sum'and t in ['G0','G1']))for t in names]);row=ci(z@b,np.sqrt(z@V@z),df)
    emit(('term',i,method,term),*row)
  def score(v,a):
   v=v-v.mean();u=np.linalg.svd(a,full_matrices=False)[0]
   return n*np.sum((u.T@v)**2)/(v@v)
  for l in (1,2,4):
   v=score(e,np.column_stack([x]+[np.r_[np.zeros(j),e[:-j]]for j in range(1,l+1)]));emit(('test',i,'BG'+str(l)),v,stats.chi2.sf(v,l))
  v=score(e**2,x);emit(('test',i,'Koenker_BP'),v,stats.chi2.sf(v,k-1))
  emit(('test',i,'JB'),*stats.jarque_bera(e))
  v=max(abs(e.cumsum()))/np.sqrt(ss);emit(('test',i,'CUSUM_OLS'),v,stats.kstwobign.sf(v))
  emit(('test',i,'DW'),np.diff(e)@np.diff(e)/ss)
  ec=e-e.mean()
  for l in range(1,5):emit(('test',i,'ACF'+str(l)),ec[:-l]@ec[l:]/(ec@ec))
 ck(len(design)==23 and len(P)==1916 and all(np.isfinite(t).all()for t in P.values()),'grid')
 with output.open('x',newline='')as f:
  w=csv.writer(f)
  for key,row in P.items():w.writerow([*key,*row])
