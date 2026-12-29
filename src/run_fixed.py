"""Run only on an independently verified set of archived inputs."""
import sys,hashlib,csv,json,shutil,subprocess
from pathlib import Path
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base))
import design,grad,sensitivity,physical,windows,delta,finance
def check(v):
 if not v:raise ValueError('input or output contract')
def verify(src,lock,sha):
 check(lock.is_file() and not lock.is_symlink())
 b=lock.read_bytes();check(hashlib.sha256(b).hexdigest()==sha)
 def distinct(items):
  check(len(dict(items))==len(items))
  return dict(items)
 h=json.loads(b,object_pairs_hook=distinct)
 check(not src.is_symlink() and set(h)==set('auditcoef.csv auditplan.csv P02.csv P03.csv P04.csv P06.csv beta.csv coef.csv cov.csv index.csv months.csv nom.csv quantiles.csv spec.csv temp.csv windows x13.csv'.split())=={a.name for a in src.iterdir()})
 for name,key in h.items():
  p=src/name;check(not p.is_symlink() and p.is_file() and hashlib.sha256(p.read_bytes()).hexdigest()==key)
def run(src,lock,sha,dst):
 check(__debug__ and not dst.exists() and src.resolve() not in dst.resolve().parents)
 verify(src,lock,sha)
 validate_profile(src)
 dst.mkdir();meta=base/'meta'
 def read(name,head=False,root=src):
  with (root/name).open()as f:return list((csv.DictReader if head else csv.reader)(f))
 D={n:read(n+'.csv',True) for n in ['P02','P03','P04','P06']}
 D['P01']=read('models.csv',True,meta)
 D['P05']=[dict(zip(['case','duration','TC','N','P359001','P560002'],r,strict=True)) for r in read('scenarios.csv',False,meta)[1:]]
 for a in D['P01']:
  rows,_,_=design.build(a,D['P02'],D['P04']);design.save(dst/(a['id']+'.csv'),rows)
 physical.run(meta,src,dst/'core.csv');windows.run(meta,src,dst/'points.csv')
 G,F=grad.calculate(D.__getitem__,read('cov.csv'))
 with (dst/'grad.csv').open('x',newline='')as f:csv.writer(f).writerows(G)
 (dst/'forms.json').write_text(json.dumps(F))
 shutil.copyfile(src/'quantiles.csv',dst/'quantiles.csv')
 delta.run(meta,dst,dst/'delta.csv');(dst/'quantiles.csv').unlink()
 D['P01']+=read('auditplan.csv',True);D['P04']+=read('auditcoef.csv',True)
 sensitivity.compute(D.__getitem__,read,dst/'sensitivity.csv')
 finance.run(meta,src,dst/'finance.csv')
 import table
 table.build(src,dst)
 subprocess.run([sys.executable,'-I','-B',str(base/'plot.py'),str(dst)],check=True)
 verify(src,lock,sha)
 check(len(list(dst.rglob('*.csv')))==19 and len(list(dst.rglob('*.svg')))==3 and len(list(dst.rglob('*.pdf')))==3)
 (dst/'complete.json').write_text(json.dumps({p.relative_to(dst).as_posix():hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(dst.rglob('*')) if p.is_file()},indent=2))
def validate_profile(src):
 from math import isfinite
 with (base/'meta'/'schema.json').open() as f:spec=json.load(f)
 for name,(n,width,header,num) in spec.items():
  with (src/name).open(encoding='utf-8',newline='') as f:
   reader=csv.reader(f)
   if header:check(next(reader)==header)
   count=0
   for row in reader:
    check(len(row)==width and all(isfinite(float(row[j])) for j in num if row[j] or not(name=='nom.csv' and j==6)))
    count+=1
   check(count==n)
 def records(name):
  with (src/name).open() as f:return list(csv.reader(f))
 check({r[0] for r in records('auditplan.csv')[1:]}=={'F0961','E4BM_MATCH','E4BM_DFLOW'})
 for name in ['temp.csv','x13.csv']:
  groups={}
  for row in records(name):
   key=tuple(row[:1] if name=='temp.csv' else row[:4])
   groups.setdefault(key,[]).append(row[1 if name=='temp.csv' else 4])
  check({k[0] for k in groups}=={'SA','BM'} and all(v==design.months for v in groups.values()))
if __name__=='__main__':
 a,b,c,d=sys.argv[1:];run(Path(a),Path(b),c,Path(d))
