"""Standalone exact audit. Requires only the CSV files, samples.npz and NumPy."""
import csv
from fractions import Fraction as F
import numpy as np

def rows(name):
    with open(name+'.csv') as f:return list(csv.DictReader(f))

def verify():
    paths,turns=rows('paths'),rows('turns')
    assert len(paths)==6 and len(turns)==7
    for case,M in [('L15',2),('L16',4)]:
        a=F(.005)
        with np.load('samples.npz') as data:
            x,y,p,q=data[case]
        assert len(x)==33728 and np.array_equal(x[1:],y[:-1])
        v=list(map(F,map(float,x)))+[F(float(y[-1]))]
        p,q=[list(map(F,map(float,z))) for z in (p,q)]
        group=[r for r in paths if r['case']==case]
        assert [int(r['count']) for r in group]==list(range(1,M+1))
        b=F(group[-1]['max_count_critical'])
        assert b>a and v[0]>=b
        # Test reachability by summing minimum travel times to the level and back.
        def reaches(x,y,r,s,t,strict):
            if max(x,y)>t:return True
            if max(x,y)==t and not strict:return True
            if not r or not s:return False
            dt=(t-x)/r+(t-y)/s
            return dt<1 if strict else dt<=1
        active=[False,False]; upper=[0,0]
        for i,(r,s) in enumerate(zip(p,q)):
            l,h=v[i:i+2]
            assert r>=0 and s>=0 and -s<=h-l<=r
            for j,t in enumerate((a,b)):
                # At b test the right limit: peaks must strictly exceed b.
                high=reaches(l,h,r,s,t,bool(j))
                low=reaches(-l,-h,s,r,t,True)
                assert not (high and low)
                if low:active[j]=False
                if high and not active[j]:
                    active[j]=True;upper[j]+=1
        assert upper[0]==M and upper[1]<M
        for k,row in enumerate(group,1):
            assert F(row['max_count_critical'])==b and row['inclusive']=='1'
            assert row['relative_pct']==f'{float(100*(b/a-1)):.8f}'
            inserts={}
            for z in turns:
                if z['case']!=case or int(z['count'])!=k:continue
                i,t,h=int(z['gap']),F(z['time']),F(z['value'])
                assert i not in inserts and 0<=i<len(p) and 0<t<1 and h>=b
                assert -q[i]*t<=h-v[i]<=p[i]*t
                assert -q[i]*(1-t)<=v[i+1]-h<=p[i]*(1-t)
                inserts[i]=h
            assert len(inserts)==int(row['turns'])==k-1
            for t in (a,b):
                seen=False;n=0
                for i,x in enumerate(v):
                    for value in ((x,inserts[i]) if i in inserts else (x,)):
                        if value< -t:seen=False
                        if value>=t and not seen:n+=1;seen=True
                assert n==k
        print(case,'verified',M,'paths, critical',float(b),'right limit',upper[1])
if __name__=='__main__':verify()
