"""Fixed design interface. No selection, fitting or forecast."""
from pathlib import Path
import csv,hashlib,json,io,math
import numpy as np
def require(ok,n):
 if not ok:raise ValueError(n)
months=[f'{2016+(3+j)//12}-{1+(3+j)%12:02}' for j in range(106)]
def build(a,s,c):
 i=a['id'];p,n,k,df=[int(a[j])for j in ['p','n','k','df']]
 ix=np.arange(months.index(a['start']),months.index(a['end'])+1)
 require(len(ix)==n and n-k==df and df>=30,'sample')
 def tr(v,m):
  rows=[r for r in s if r['plant']==a['plant']and r['series']==v]
  require([r['month']for r in rows]==months and m in ['D','L'],v)
  data=np.array([float(r['value'])for r in rows]);require(np.isfinite(data).all(),v)
  return np.r_[np.nan,np.diff(data)] if m=='D'else data
 y=tr('G',a['y']);cols={'Intercept':np.ones(n)};line=[]
 def append(v,m,q):
  z=y if v=='Y'else tr(v,m)
  for lag in range(int(v=='Y'),int(q)+1):
   term=f'{v}_L{lag}';first=ix[0]-lag-int(m=='D')
   require(first>=0 and term not in cols,term)
   cols[term]=z[ix-lag];line.append([i,term,v,m,lag,months[first],months[ix[-1]-lag]])
 append('Y',a['y'],p)
 for order in a['orders'].split(';'):append(*order.split(':'))
 for v in filter(None,a['controls'].split(';')):cols[v]=tr(v,'L')[ix]
 b=[r for r in c if r['id']==i]
 require([r['term']for r in b]==list(cols)and [int(r['position'])for r in b]==list(range(1,k+1)),'terms')
 X=np.column_stack(list(cols.values()));rank=int(np.linalg.matrix_rank(X));require(rank==k,'rank')
 yy=y[ix];xb=X@np.array([float(r['beta'])for r in b]);res=yy-xb
 require(np.isfinite(res).all(),'nonfinite')
 adj=1-(res@res)/df/np.var(yy,ddof=1)
 return [{'month':months[t],'y':yy[j],**{key:v[j]for key,v in cols.items()},'xb':xb[j],'res':res[j]}for j,t in enumerate(ix)],line,[n,k,df,rank,float(adj)]
def save(p,rows):
 with p.open('x',newline='')as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
