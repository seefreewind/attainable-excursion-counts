"""Exploratory comparison keeping the Phase112 Python input and knot sweeps."""
from benchmark import *
import inspect

# Reuse the unchanged conversion, feasibility and minimum scan.
prefix=inspect.getsource(exact_spectrum).split('    # Remainder')[0]
from exact import scale
exec(prefix.replace('def exact_spectrum','def prefix_data')+'    return L,U,P,Q,a,m\n')

def python_filter(*args):
    L,U,P,Q,a,m=prefix_data(*args)
    if not P:return m,int(U[0]>=a)
    high=True
    count=0
    lo=hi=-1
    for i,(p,q) in enumerate(zip(P,Q)):
        while True:
            x,y,r,s=(U[i],U[i+1],p,q) if high else (-L[i],-L[i+1],q,p)
            if lo>=r or min(x+r,y+s)<a+int(not high):break
            A=max(0,a-x)
            if r:
                rem=r*min(s,y+s-a)
                floor,ceil=(rem//s,-(-rem//s)) if s else (r,r)
                if (A>floor if high else A>=ceil) or lo>=ceil:break
                if hi>=ceil:return exact_spectrum(*args)
                lo=2*a+s*max(A,lo)//r
                hi=2*a-(-s*max(A,hi)//r)
            else:
                if hi>=0:return exact_spectrum(*args)
                lo=hi=2*a
            count+=high
            high=not high
        lo=max(-1,lo-r)
        hi=max(-1,hi-r)
    return m,count

if __name__=='__main__':
    cset={'R101','R112','P1','P8','L1','L2','L8','L16'}
    ref={(r['case'],int(r['b']),r['mode']):r for r in csv.DictReader(open('results.csv'))}
    rows=[]
    for c in [c for name in ['cases','stress_cases','local'] for c in csv.DictReader(open('../phase111/'+name+'.csv')) if c['id'] in cset]:
        for b in (12,10):
            args=readtrace(c,b),float(c['K']),float(c['B'])
            for mode in ['base','band','full','project']:
                data=projected(*args) if mode=='project' else prepare(*args,mode)
                r=ref[c['id'],b,mode]
                start=time.perf_counter_ns()
                v=python_filter(*data)
                ms=(time.perf_counter_ns()-start)*1.e-6
                assert v==(int(r['minimum']),int(r['maximum']))
                rows.append(dict(case=c['id'],b=b,mode=mode,reference_ms=r['reference_ms'],python_ms=ms,cpp_ms=r['adaptive_ms']))
    assert len(rows)==64
    save('ablation',rows)
    for label in ('reference_ms','python_ms','cpp_ms'):
        print(label,sum(float(row[label]) for row in rows))
    print('median ref/python',np.median([float(row['reference_ms'])/row['python_ms'] for row in rows]))
