"""Independent path enumeration plus Fourier-Motzkin projection. a=1."""
from itertools import product, combinations_with_replacement
from collections import Counter
from test_interval import project,prepare,cutoff
from test_critical import exact_spectrum
import csv

def paths(l,u,p,q,d):
    states={(x,x>=d,int(x>=d)) for x in range(l[0]*d,u[0]*d+1)}
    for i,(r,s) in enumerate(zip(p,q)):
        for j in range(d):
            states={(y,y>=d or (on and y>=-d),k+int(not on and y>=d))
                    for x,on,k in states for y in range(x-s,x+r+1)
                    if j+1<d or l[i+1]*d<=y<=u[i+1]*d}
    return {k for _,_,k in states}

def check():
    stats=Counter()
    for boxes in product(list(combinations_with_replacement([-2,0,2],2)),repeat=3):
        l,u=zip(*boxes)
        for a,b,c,e in product([0,2,4],repeat=4):
            p,q=(a,c),(b,e)
            data=l,u,p,q
            simple=paths(*data,1)
            if not simple:
                try:prepare(*data)
                except ValueError:stats['infeasible']+=1;continue
                raise AssertionError(data)
            stats['feasible']+=1
            if 0 in p+q:stats['zero_rate']+=1
            low,high=exact_spectrum(*data,1)
            assert low==min(simple)
            target=set(range(low,high+1))
            for d in [2,4,8,16]:
                got=paths(*data,d)
                if got==target:break
            assert got==target,(data,target,got)
            stats['multi_count']+=int(low<high)
            stats['three_or_more_counts']+=int(high-low>=2)
            D=prepare(*data)
            for m in (1,2,3,4):
                t,cl=project(*data,m)
                assert cutoff(D,m)==(t,cl),(data,m)
                assert (t>1 or (t==1 and cl))==(high>=m)
                stats['empty' if not t else 'closed' if cl else 'open']+=1
            assert high<=3
    return stats
if __name__=='__main__':
    stats=check();print(stats)
    with open('stress.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow(['metric','total']);w.writerows(sorted(stats.items()))
