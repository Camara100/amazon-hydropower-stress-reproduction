"""Deterministic Eligible windows M01/M02 replay. Uses prepared inputs and fixed coefficients only."""
import csv, calendar, math
def require(test, msg):
    if not test:
        raise ValueError(msg)
def month(j):
    year, m = divmod(2016*12 + 3 + j, 12)
    return f'{year}-{m+1:02d}'
def run(meta, data, output):
    def read(folder, name):
        with (folder/name).open(encoding='utf-8',newline='') as f:
            return list(csv.DictReader(f))
    plans = read(meta,'models.csv')
    cases = read(meta,'scenarios.csv')
    def values(name, col, n):
        rr = read(data,name)
        x = {(r['plant'],r[col],r['month']):float(r['value']) for r in rr}
        require(len(rr)==len(x)==n and all(map(math.isfinite,x.values())),name)
        return x
    series = values('P02.csv','series',1166)
    support = values('P03.csv','variable',424)
    require({k[1] for k in support}=={'N','P359001','P560002'},'support fields')
    beta = read(data,'P04.csv')
    with (data/'windows').open() as f: starts=list(csv.reader(f))
    require(len(beta)==105 and len(starts)==2696 and len(set(map(tuple,starts)))==2696,'input size')
    result=[]
    count=0
    for plan in plans:
      for mechanism in ('M01','M02'):
        plant, key = plan['plant'], plan['id']
        ar = int(plan['p'])
        diff = plan['y']=='D'
        orders = [r.split(':') for r in plan['orders'].split(';')]
        controls = list(filter(None,plan['controls'].split(';')))
        def base(v,mode,t):
            now=series[plant,v,month(t)]
            return now-series[plant,v,month(t-1)] if mode=='D' else now
        terms = [(v,mode,l) for v,mode,q in orders for l in range(int(q)+1)]
        labels=['Intercept']+[f'Y_L{i+1}' for i in range(ar)]+[f'{v}_L{l}' for v,mode,l in terms]+controls
        rows = [r for r in beta if r['id']==key]
        require([r['term'] for r in rows]==labels and len(labels)==int(plan['k']),key)
        b = [float(r['beta']) for r in rows]
        require(all(map(math.isfinite,b)),key)
        def dot(z):
            return math.fsum(x*y for x,y in zip(b,z,strict=True))
        groups={}
        for i,w,start in starts:
            if i==key:groups.setdefault(w,[]).append(start)
        require(groups['W2']==[month(j)for j in range(47,95)],'anchors')
        eligible=[r for r in cases if r['case'] not in {'P01','P02','P03','CSP'} or 'P359001' in plan['orders']]
        results={}
        for start in groups['W1']:
            t=[month(j)for j in range(106)].index(start)
            path=[]; weights=[]
            for j in range(12):
                a=t+j
                z=[1]+[path[j-l] if l<=j and mechanism=='M01' else base('G',plan['y'],a-l) for l in range(1,ar+1)]
                z.extend(base(v,mode,a-l) for v,mode,l in terms)
                z.extend(base(v,'L',a) for v in controls)
                path.append(dot(z))
                log_g=series[plant,'G',month(t-1)]+math.fsum(path) if diff else path[-1]
                hours=24*calendar.monthrange(*map(int,month(a).split('-')))[1]
                weights.append(hours*math.exp(log_g))
            for case in eligible:
                d=int(case['duration'][1:])
                amp=dict(zip(('TC','N','P359001','P560002'),map(float,[case[k] for k in ['temperature_increment_C','flow_fraction','rain_359001_fraction','rain_560002_fraction']])))
                def shift(v,j):
                    if j<0 or j>=d:return 0.
                    if v=='TC':return amp[v]
                    level=support[plant,v,month(t+j)]
                    require(level>0 or (level==0 and v!='N'),'support')
                    return math.log1p(amp[v]) if level else 0.
                changes=[]; weighted=[];vals=[]
                for j in range(12):
                    z=[0]+[changes[j-l] if l<=j and mechanism=='M01' else 0. for l in range(1,ar+1)]
                    z.extend(shift(v,j-l)-(shift(v,j-l-1) if mode=='D' else 0.) for v,mode,l in terms)
                    changes.append(dot(z+[0]*len(controls)))
                    instant=100*math.expm1(math.fsum(changes) if diff else changes[-1])
                    weighted.append(instant*weights[j])
                    cum=math.fsum(weighted)/math.fsum(weights[:j+1])
                    require(math.isfinite(cum+instant),'response')
                    vals.append((instant,cum))
                results.setdefault((case['case'],case['duration']),{})[start]=vals
                count+=1
        for (case,duration),paths in results.items():
            for window,anchors in groups.items():
                n=len(anchors)
                pairs=list(zip(*(paths[a] for a in anchors),strict=True))
                I,A=[[list(x[q] for x in p) for p in pairs]for q in range(2)]
                fields=[math.fsum(v)/n for v in I+A]
                for j in (0,2,5,11):
                    fields.extend([math.fsum(math.log1p(v/100)for v in I[j])/n,min(A[j]),max(A[j]),max(I[j])-min(I[j])])
                result.append([key,window,mechanism,case,duration,n,*fields])
    require(len(result)==4530 and count==39220,'grid')
    with output.open('x',newline='') as f:csv.writer(f).writerows(result)
