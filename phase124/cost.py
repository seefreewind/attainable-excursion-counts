from interval_cut import prepare,cutoff
from time import process_time_ns
from statistics import median
import csv,platform
def bench():
    print(platform.platform(), platform.python_version())
    with open('cost.csv','w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['gaps','preliminary','queries','median_ms','runs_ms'])
        for n in (64,128,256,512,1024,2048):
            data=prepare(range(n+1),range(n+1),[1]*n,[0]*n)
            times={0:[],20:[]}
            for i in range(5):
                for k in ((0,20) if i%2==0 else (20,0)):
                    info={}
                    start=process_time_ns()
                    t=cutoff(data,1,info,warmup=k)
                    times[k].append((process_time_ns()-start)/1e6)
                    assert t==(n,True)
                    assert info['queries']==(n if not k else 21)
            for k,ts in times.items():
                w.writerow([n,k,n if not k else 21,f'{median(ts):.3f}',' '.join(map(str,ts))])
            print(n,median(times[0]),median(times[20]),flush=True)
if __name__=='__main__':bench()
