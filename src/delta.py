"""Use fixed quadratic forms. Quantiles are archived summaries only."""
import math,json,csv
def run(meta,data,output):
 def check(x):
  if not x:raise ValueError('interval contract')
 def rows(f):
  with (data/f).open() as s:return list(csv.reader(s))
 pts={}
 for i,w,m,c,d,n,*v in rows('points.csv'):
  if (w,m)==('W2','M01'):
   check(n=='48')
   for j in [1,3,6,12]:
    for l,t in enumerate('IA'):
     k=i,c,d,str(j),t
     check(k not in pts)
     pts[k]=float(v[j-1+l*12])
 q=rows('quantiles.csv')
 mc={tuple(r[:6]):list(map(float,r[6:]))for r in q}
 forms=json.loads((data/'forms.json').read_bytes())
 check(len(mc)==len(q)==len(forms)==4416 and len(pts)==2208)
 out=[]
 for i,b,c,d,h,t,var,crit in forms:
  k=i,b,c,d,str(h),t
  point=pts[i,c,d,str(h),t]
  check(var>=0 and crit>0 and point>-100 and b in ('HC1','HAC4'))
  lo,hi=[100*math.expm1(math.log1p(point/100)+sign*crit*math.sqrt(var)) for sign in (-1,1)]
  a,x,s,p,r,u,y,z,v=mc.pop(k)
  check(all(map(math.isfinite,[point,lo,hi,a,x,s,p,r,u,y,z,v])) and all(j.is_integer() for j in (a,x,s)) and a+x==20000 and 0<s<=a and x>=0 and p<=r<=u and y<=z<=v)
  out.append([*k,point,lo,hi,a,x,s,p,r,u,y,z,v])
 check(not mc)
 with output.open('x',newline='')as f:csv.writer(f).writerows(out)
