"""Aggregate replay from archived model outputs. No observational input."""
import csv, math, sys, subprocess, json, hashlib
from pathlib import Path
import descriptive
BASE = Path(__file__).resolve().parent
import io
EXPECTED = {'delta_inputs.csv': 'e6d7d4eede0d123e679715a4d661d5a944d8e12e9550fbf7133d2c5b4827b8f2', 'mc_summary.csv': 'd4ff59e60f12b736ede37bc89ab7f8dbe396acc376bb5173eab8e2346fff4475', 'quarterly.csv': '409e5d6c0718f5b2c684f182648a20edb7190de3b1df9d6989798a5784d0b9ec', 'slopes.csv': '372bb3e1b7eddfa6009c970674f83c89aa547cc5cd512d83d6533105bba02c45', 'weights.csv': 'c230f76abd6294d0bb94acd7b6cc046dcf0bbe6e42054a88449a07d9622fe576'}
DATA = {}
def load_external(directory):
    DATA.clear()
    if not directory.is_dir() or directory.is_symlink():
        raise ValueError('expected an external directory of authorised files')
    if {p.name for p in directory.iterdir()} != set(EXPECTED):
        raise ValueError('expected exactly five specified files, see docs/aggregate.md')
    snapshot = {}
    for name, digest in EXPECTED.items():
        p = directory / name
        if p.is_symlink() or not p.is_file():
            raise ValueError('expected a regular file: ' + name)
        raw = p.read_bytes()
        if hashlib.sha256(raw).hexdigest() != digest:
            raise ValueError('input digest mismatch: ' + name)
        snapshot[name] = raw
    DATA.update(snapshot)
def valid(condition, where):
    if not condition:
        raise ValueError(where)
def read(name):
    return list(csv.reader(io.StringIO(DATA[name].decode('utf8'),newline='')))
def keyed(name, n, count):
    rows = read(name)
    index = {tuple(r[:n]): list(map(float, r[n:])) for r in rows}
    valid(len(index)==len(rows)==count and all(math.isfinite(x) for v in index.values() for x in v),name)
    return index
def write(folder, name, rows):
    with (folder/name).open('x',newline='',encoding='utf8') as f:
        csv.writer(f).writerows(rows)
def response(a,b,r,mechanism):
    order = int(a['p'])
    duration = int(r['duration'][1:])
    amplitudes = {'TC':float(r['temperature_increment_C']), 'N':math.log1p(float(r['flow_fraction'])),
                  'P359001':math.log1p(float(r['rain_359001_fraction'])),
                  'P560002':math.log1p(float(r['rain_560002_fraction']))}
    terms = [item.split(':') for item in a['orders'].split(';')]
    changes, answer = [], []
    for j in range(12):
        parts = []
        if mechanism=='M01':
            parts.extend(b[f'Y_L{l}']*changes[j-l] for l in range(1,min(order,j)+1))
        for variable, mode, lag in terms:
            for l in range(int(lag)+1):
                k = j-l
                factor = int(0<=k<duration)-int(mode=='D' and 0<=k-1<duration)
                parts.append(b[f'{variable}_L{l}']*(factor*amplitudes[variable]))
        changes.append(math.fsum(parts))
        answer.append(100*math.expm1(math.fsum(changes) if a['y']=='D' else changes[-1]))
    return answer
def physical():
    with (BASE/'meta/models.csv').open() as f: models=list(csv.DictReader(f))
    with (BASE/'meta/scenarios.csv').open() as f: cases=list(csv.DictReader(f))
    slopes=keyed('slopes.csv',2,85)
    weights=keyed('weights.csv',5,1800)
    groups={}
    for (i,w,m,n,h),values in weights.items():
        valid(not w.startswith('W6') and m in ('M01','M02') and int(n)>=10 and len(values)==int(h) and min(values)>0 and abs(math.fsum(values)-1)<1e-12,'weights')
        groups.setdefault((i,w,m,n),{})[int(h)]=values
    valid(len(groups)==150 and all(set(x)==set(range(1,13)) for x in groups.values()),'scope')
    out,core=[],[]
    for a in models:
        i=a['id']
        b={term:v[0] for (model,term),v in slopes.items() if model==i}
        for m in ('M01','M02'):
            for r in cases:
                c,d=r['case'],r['duration']
                if (float(r['rain_359001_fraction']) or float(r['rain_560002_fraction'])) and 'P359001' not in a['orders']:continue
                I=response(a,b,r,m)
                for (mid,w,mech,n),matrix in groups.items():
                    if i!=mid or m!=mech:continue
                    A=[math.fsum(x*y for x,y in zip(I[:h],matrix[h],strict=True)) for h in range(1,13)]
                    valid(all(math.isfinite(v) for v in I+A),'path')
                    out.append([i,w,m,c,d,n,*I,*A])
                    if w=='W2' and m=='M01':
                        for h in (1,3,6,12):core.append([i,c,d,h,n,I[h-1],A[h-1]])
    valid(len(out)==3426 and len(core)==1104,'grid')
    return out,core
def inference(core):
    pts={(i,c,d,str(h),t):x for i,c,d,h,n,u,v in core for t,x in zip('IA',[u,v])}
    mc=keyed('mc_summary.csv',6,4416)
    output=[]
    for key,(q,critical) in keyed('delta_inputs.csv',6,4416).items():
        i,b,c,d,h,t=key
        x=pts[i,c,d,h,t]
        valid(q>=0 and critical>0 and x>-100,'delta')
        l,u=[100*math.expm1(math.log1p(x/100)+s*critical*math.sqrt(q)) for s in (-1,1)]
        a,z,k,p,r,v,f,g,j=mc.pop(key)
        valid(a+z==20000 and min(a,z)>=0 and 0<k<=a and all(y.is_integer() for y in (a,z,k)) and p<=r<=v and f<=g<=j,'counts')
        output.append([*key,x,l,u,a,z,k,p,r,v,f,g,j])
    return output
def financial():
    refs=keyed('quarterly.csv',3,8)
    rows=[['model','n','term','coefficient','HC3_low','HC3_high','HAC1_low','HAC1_high']]
    for i,j in [('F001','G0'),('F007','G0'),('F007','G1'),('F007','Sum')]:
        bounds=[]
        for method in ('HC3','HAC1'):
            n,df,b,se,t=refs[i,j,method]
            valid(0<df<n and se>0 and t>0 and (n,df,b)==tuple(refs[i,j,'HC3'][:3]),'quarter')
            bounds.extend([b-t*se,b+t*se])
        rows.append([i,int(n),j,b,*bounds])
    return rows
def main(dst,graphics):
    paths,core=physical()
    intervals=inference(core)
    table=financial()
    descriptive.build(None,None,dst)
    write(dst,'means.csv',paths)
    write(dst,'core.csv',[['id','case','duration','h','n','I_pct','A_pct'],*core])
    write(dst,'delta.csv',intervals)
    write(dst,'table4.csv',table)
    if graphics:
        subprocess.run([sys.executable,'-I','-B','-X','utf8',str(BASE/'plot.py'),str(dst)],check=True)
    products={p.relative_to(dst).as_posix():hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(dst.rglob('*')) if p.is_file()}
    valid(len(products)==(12 if graphics else 6),'outputs')
    (dst/'complete.json').write_text(json.dumps(products,indent=2))
