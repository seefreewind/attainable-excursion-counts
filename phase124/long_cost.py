from time import process_time_ns
from statistics import median
from run_interval import csv,readtrace,prepare,sig,validate,tighten,cutoff,F,np
with open('../phase111/local.csv') as f:
    c=next(r for r in csv.DictReader(f) if r['id']=='L16')
with open('interval.csv') as f:
    rows=[r for r in csv.DictReader(f) if r['case']=='L16' and r['target']=='5']
raw=readtrace(c,10)
k,B=float(c['K']),float(c['B'])
validate(raw,k,B)
l,u,p,q=prepare(raw,k,B,'full')
with np.load('samples.npz') as data:
    x,y,_,_=data['L16']
    v=np.r_[x,y[-1]]
with open('long_cost.csv','w',newline='') as f:
    out=csv.writer(f);out.writerow(['model','queries','median_ms','runs_ms'])
    for row in rows:
        if row['model']=='refreshed':l[:-1:2]=u[:-1:2]=v[:-1:2]
        if row['model']=='point':l=u=v
        d=tighten(l,u,p,q)
        times=[]
        for _ in range(5):
            stats={}
            start=process_time_ns()
            t,cl=cutoff(d,5,stats)
            times.append((process_time_ns()-start)/1e6)
            assert (t,int(cl),stats['queries'])==(F(row['supremum']),int(row['closed']),int(row['queries']))
        out.writerow([row['model'],stats['queries'],f'{median(times):.3f}',' '.join(map(str,times))])
