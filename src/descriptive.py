"""Transcribe seven archived pairs. Produce model and scenario tables from metadata."""
import math,csv,sys,hashlib
from pathlib import Path
def build(src,sha,dest):
 meta=Path(__file__).resolve().parent/'meta'
 if src is not None and hashlib.sha256(src.read_bytes()).hexdigest()!=sha:raise ValueError('summary digest')
 pairs=None
 if src is not None:
  if src.is_symlink():raise ValueError("linked summary")
  with src.open()as f:pairs=list(csv.reader(f))
 names=['Mean','Sample standard deviation','Minimum','First quartile','Median','Third quartile','Maximum']
 if pairs is not None and (len(pairs)!=7 or any(len(x)!=2 or not all(math.isfinite(float(v)) for v in x) for x in pairs)):raise ValueError('summary pairs')
 dest.mkdir()
 def save(n,rows):
  with (dest/f'table{n}.csv').open('x',encoding='utf-8',newline='')as f:csv.writer(f).writerows(rows)
 if pairs is not None:save(1,[['Monthly temperature (°C)','SA','BM']]+[[n,*[format(float(v),'.4f')for v in r]]for n,r in zip(names,pairs)])
 def dt(x):return 'Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec'.split()[int(x[-2:])-1]+' '+x[:4]
 with (meta/'models.csv').open() as f:plans={r['id']:r for r in csv.DictReader(f)}
 out=[['Specification','Period','Outcome','p','Flow','Temp.','Rain A','Rain B','n','K','df']]
 for i,title in [('E4SA_NOD','SA primary'),('F1829','BM primary'),('F1698','SA comparator'),('F1807','BM level alternative')]:
  a=plans[i];z={v:('Δ' if m=='D' else 'L')+' '+l for v,m,l in (r.split(':')for r in a['orders'].split(';'))}
  out.append([title,dt(a['start'])+' – '+dt(a['end']),'Δg' if a['y']=='D' else 'g',a['p'],*[z.get(k,'—')for k in ('N','TC','P560002','P359001')],a['n'],a['k'],a['df']])
 save(2,out)
 with (meta/'scenarios.csv').open() as f:cases=list(csv.reader(f))[1:]
 out=[['Scenario','Air temperature','Natural flow']]
 for c in ['T01','T02','N01','N02','C11','C22']:
  values={(float(r[2]),float(r[3])) for r in cases if r[0]==c}
  if len(values)!=1:raise ValueError(c)
  a,b=values.pop();t=f'+{a:g} °C' if a else '0';q=f'−{-100*b:g}%' if b else '0'
  label=f'Combined ({t}, {q})' if a and b else f'Warming only ({t})' if a else f'Flow reduction only ({q[1:]})'
  out.append([label,t,q])
 save(3,out)
if __name__=='__main__':build(Path(sys.argv[1]),sys.argv[2],Path(sys.argv[3]))
