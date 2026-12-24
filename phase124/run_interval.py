from controls import readtrace,prepare,sig,csv,np,validate,exact_spectrum
from interval_cut import prepare as tighten,cutoff,F
def main():
    with open('critical.csv') as f:
        ref={(r['case'],int(r['target'])):(F(r['supremum']),bool(int(r['attained']))) for r in csv.DictReader(f)}
    with open('../phase111/local.csv') as f:
        cases=[r for r in csv.DictReader(f) if r['id'] in ('L15','L16')]
    with open('interval.csv','w',newline='') as out:
        w=csv.writer(out);w.writerow(['case','model','target','supremum','closed','display','queries'])
        for c in cases:
            name=c['id'];k,B=float(c['K']),float(c['B'])
            raw=readtrace(c,10);validate(raw,k,B)
            l,u,p,q=prepare(raw,k,B,'full')
            targets=(2,3) if name=='L15' else (3,4,5)
            prev={}
            for mode in ('forecast','refreshed','point'):
                if mode=='refreshed':
                    l[:-1:2]=u[:-1:2]=sig(raw[:,0],raw[:,1],k,B)
                if mode=='point':
                    with np.load('samples.npz') as data:
                        x,y,r,s=data[name]
                        assert np.array_equal(r,p) and np.array_equal(s,q)
                        v=np.r_[x,y[-1]]
                        assert np.all((l<=v)&(v<=u))
                        l=u=v
                d=tighten(l,u,p,q)
                for m in targets:
                    stats={}
                    t,closed=cutoff(d,m,stats)
                    assert (exact_spectrum(l,u,p,q,t)[1]>=m)==closed
                    if m in prev:assert (t,closed)<=prev[m]
                    if mode=='point':assert (t,closed)==ref[name,m]
                    prev[m]=(t,closed)
                    w.writerow([name,mode,m,t,int(closed),f'{float(t):.15f}',stats['queries']])
                    print(name,mode,m,float(t),closed,stats,flush=True)
if __name__=='__main__':main()
