import csv
def build(src,dst):
 with (src/'spec.csv').open() as f:n={r[0]:int(r[-1])for r in csv.reader(f)}
 with (dst/'finance.csv').open() as f:
  t={(r[1],r[2],r[3]):list(map(float,r[4:])) for r in csv.reader(f)if r[0]=='term'}
 with (dst/'table4.csv').open('x',newline='') as f:
  w=csv.writer(f);w.writerow(['model','n','term','coefficient','HC3_low','HC3_high','HAC1_low','HAC1_high'])
  for i,j in [('F001','G0'),('F007','G0'),('F007','G1'),('F007','Sum')]:
   a,b=[t[i,k,j]for k in ('HC3','HAC1')]
   if a[0]!=b[0]:raise ValueError(i)
   w.writerow([i,n[i],j,a[0],*a[4:6],*b[4:6]])
