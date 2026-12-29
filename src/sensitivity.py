import numpy as np,csv,calendar
from scipy.stats import chi2,kstwobign
from collections import defaultdict
def ck(ok,msg):
 if not ok:raise ValueError(msg)
def compute(data,read,dest):
 ser=[(r['plant'],r['month'],r['series'],float(r['value'])) for r in data('P02')]
 coeff=[(r['id'],'HC1',r['term'],float(r['beta'])) for r in data('P04')]
 alt=[(i,m,j,float(x))for i,m,j,x in read('coef.csv')]
 t=[(u,m,None,*map(float,v)) for u,m,*v in read('temp.csv')]
 plan=[(r['id'],0,0,r['plant'],0,r['y'],int(r['p']),r['orders'],r['controls'],r['start'],r['end'],int(r['n']),int(r['k']),int(r['df'])) for r in data('P01')]
 extra=defaultdict(list)
 for u,m,c,d,month,phys,delta,value in read('x13.csv'):
  delta,value=float(delta),float(value)
  ck(abs(value-(delta if month>=m else 0))<1e-10,'conditional')
  extra[u,m,c,d].append(value)
 with dest.open('x',newline='')as f:
  emit=csv.writer(f).writerow
  for i,_,_,u,_,mode,p,orders,ctl,start,end,n,k,df in plan:
   mm=[m for a,m,v,x in ser if a==u and v=='G'];ix=np.arange(mm.index(start),106)
   s={v:np.array([x for a,m,j,x in ser if a==u and j==v])for v in set(r[2]for r in ser if r[0]==u)}
   def tr(x,z):return np.r_[np.nan,np.diff(x)]if z=='D'else x
   y=tr(s['G'],mode);idx=np.arange(47,95)[:,None]+np.arange(12)
   hours=np.array([calendar.monthrange(*map(int,m.split('-')))[1]*24 for m in mm])[idx]
   for variant in ['base']+(['TC','TA','STLC']if any(r[0]==i for r in alt)else []):
    bn={j:x for a,m,j,x,*_ in (coeff if variant=='base'else alt)if a==i and m==('HC1'if variant=='base'else variant)}
    X={'Intercept':np.ones(106)};X.update({f'Y_L{l}':np.roll(y,l)for l in range(1,p+1)});groups={}
    for block in orders.split(';'):
     v,z,q=block.split(':');q=int(q)
     val=s[v]
     if v=='TC':
      zt=z
      if variant!='base':val=np.array([r[{'TC':3,'TA':4,'STLC':5}[variant]]for r in t if r[0]==u])
     groups[v]=np.arange(len(X)-1,len(X)+q)
     for l in range(q+1):X[f'{v}_L{l}']=np.roll(tr(val,z),l)
    for v in filter(None,(ctl or '').split(';')):X[v]=s[v]
    ck(list(X)==list(bn),i);b=np.array(list(bn.values()));x=np.array(list(X.values())).T;U=x[ix]
    e=y[ix]-U@b;ss=e@e;adj=1-ss/df/np.var(y[ix],ddof=1);root=max(abs(np.roots(np.r_[1,-b[1:p+1]])))
    if variant=='base':
     Q=np.linalg.svd(U,full_matrices=False)[0];hat=(Q**2).sum(1);cook=hat*(e/(1-hat))**2*df/k/ss
     for j,r in enumerate(ix):emit(['cook',i,mm[r],hat[j],cook[j]])
     def score(a,v,g):
      h=np.linalg.svd(a,full_matrices=False)[0];w=v-v.mean()
      return chi2.sf(n*np.sum((h.T@w)**2)/(w@w),g)
     def bg(l):return score(np.column_stack([U]+[np.r_[np.zeros(j),e[:-j]]for j in range(1,l+1)]),e,l)
     g=(e-e.mean())/e.std();jb=n*((g**3).mean()**2/6+((g**4).mean()-3)**2/24)
     cu=kstwobign.sf(max(abs(e.cumsum()))/np.sqrt(n*ss/df))
     C=np.corrcoef(U[:,1:].T);vif=np.diag(np.linalg.inv(C)).max()
     det=lambda a:np.linalg.slogdet(C[np.ix_(a,a)])[1]
     gv=max(np.exp((det(a)+det(np.setdiff1d(np.arange(k-1),a))-np.linalg.slogdet(C)[1])/(2*len(a)))for a in groups.values())
     ll=n*(np.log(2*np.pi*ss/n)+1)
     emit(['diag',i,n,k,df,adj,ll+2*(k+1),ll+np.log(n)*(k+1),bg(4),bg(12),score(U,e**2,k-1),jb,chi2.sf(jb,2),cu,root,vif,gv,max(hat)])
     continue
    emit(['model',i,variant,adj,root,ss])
    L=np.eye(12);base=x[idx].copy()
    for l in range(1,p+1):L-=b[l]*np.eye(12,k=-l);base[:,l:,l]=0
    T=np.linalg.inv(L)
    if mode=='D':T=T.cumsum(0)
    W=hours*np.exp((base@b)@T.T+(s['G'][idx[:,0]-1,None]if mode=='D'else 0))
    for amp in range(3):
     for length in ([1,3,12]if amp else [1]):
      c=f'T0{amp}'if amp else 'C00';d=f'D{length:02d}'
      for m in ['all']+(['2020-03','2022-03','2024-02']if variant=='TC'else []):
       if m=='all':dx=amp*(np.arange(12)<length);wt=W
       else:
        j=mm.index(m);dx=np.array(extra[u,m,c,d][j:j+12]);wt=W[[j-47]]
       if zt=='D':dx=np.diff(dx,prepend=0)
       I=100*np.expm1(T@np.convolve(dx,b[groups['TC']+1])[:12])
       A=(wt*I).cumsum(1)/wt.cumsum(1)
       for h in range(12):emit(['path',i,variant,c,d,m,h+1,I[h],A[:,h].mean(),A[:,h].min(),A[:,h].max()])
