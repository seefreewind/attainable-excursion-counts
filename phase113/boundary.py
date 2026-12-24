from adaptive import np,adaptive_spectrum
import csv
from collections import Counter

def grid():
    for p in range(1,65):
        for q in range(1,65):
            (m,M),route=adaptive_spectrum(np.ones(2),np.ones(2),np.array([float(p)]),np.array([float(q)]),1.,report=True)
            assert (m,M)==(1,1+(p*q-1)//(2*(p+q)))
            yield p,q,m,M,route

if __name__=='__main__':
    rows=list(grid())
    with open('boundary.csv','w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['p','q','min','max','route'])
        w.writerows(rows)
    print(Counter(r[-1] for r in rows))
