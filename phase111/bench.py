import csv,sys,subprocess,itertools,platform
from pathlib import Path
from time import perf_counter as clock
import numpy as np
sys.path[:0]=['tmp','../phase106','../phase107','../phase109']
from study import spectrum
from evaluate import save

def inputs():
    src=['cases','stress_cases','local']
    def read(s):
        with open(s+'.csv') as f:yield from csv.DictReader(f)
    key=lambda z:tuple(map(float,list(z.values())[1:]))
    old={key(c) for s in ['cases','stress_cases','historical'] for c in read('../phase107/'+s)}
    cases=[c for s in src for c in read(s)]
    keys=set(map(key,cases))
    assert len(keys)==len(cases)==48 and not keys&old
    return cases

def readtrace(c,b):
    text=' '.join(['32','F',*list(c.values())[1:],'8','1','.38','1'])
    z=subprocess.run(['./run',str(b)],cwd='tmp',input=text,text=True,capture_output=True)
    if z.returncode:raise RuntimeError((c,z.stderr[-200:]))
    return np.fromfile('tmp/steps.bin').reshape(int(z.stderr.split()[-1]),19)

def sig(a,q,k,B):
    x=a/B
    return q/a-np.sqrt(k*(10*x**10+1.5*x**-1.5))

def prepare(raw,k,B,mode):
    A,Q,_,_,_,_,L,H,d,e,al,ah,ql,qh,bl,bh,rl,rh,_=raw.T
    x=sig(A[0],Q[0],k,B)
    p=np.maximum(0,e);q=np.maximum(0,-d)
    l,u=np.r_[x,L],np.r_[x,H]
    if mode=='base':return l,u,p,q
    if mode=='band':
        lo=l[:-1]-q;hi=u[:-1]+p
        idx=np.flatnonzero(((lo<=-.005)&(hi>=-.005))|((lo<=.005)&(hi>=.005)))
    else:
        assert mode=='full'
        idx=np.arange(len(A))
    if not len(idx):return l,u,p,q
    def mid(a,r,s):return a[idx]+.375*r[idx]+.125*s[idx]
    x,y=mid(A,al,bl),mid(A,ah,bh)
    def mul(a,b,c,d):
        return np.array([a*c,a*d,b*c,b*d])
    v=mul(mid(Q,ql,rl),mid(Q,qh,rh),1/y,1/x)
    lmid=v.min(0)-np.sqrt(k*(10*(y/B)**10+1.5*(x/B)**-1.5))-1e-12
    umid=v.max(0)-np.sqrt(k*(10*(x/B)**10+1.5*(y/B)**-1.5))+1e-12
    def split(w):
        w[idx]*=.5
        return np.insert(w,idx,w[idx])
    return np.insert(l,idx+1,lmid),np.insert(u,idx+1,umid),split(p),split(q)

def validate(raw,k,B):
    A,Q,Ba,Bq,Ca,Cq,L,H,d,e,al,ah,ql,qh,bl,bh,rl,rh,now=raw.T
    assert np.isfinite(raw).all() and np.all((L<=now)&(now<=H))
    for r,x,s in [(al,Ba,ah),(ql,Bq,qh),(bl,Ca,bh),(rl,Cq,rh)]:
        assert np.all((r<=x)&(x<=s))
    l,u,p,q=prepare(raw,k,B,'full')
    for t in np.linspace(0,1,17):
        def z(v,a,b):return v+(t-.5*t*t)*a+.5*t*t*b
        area=z(A,Ba,Ca);flow=z(Q,Bq,Cq)
        x=area/B
        cp=k*(100*x**10-2.25*x**-1.5)/(2*area*np.sqrt(k*(10*x**10+1.5*x**-1.5)))
        g=((1-t)*Bq+t*Cq)/area-(flow/area**2+cp)*((1-t)*Ba+t*Ca)
        assert np.all((d<=g)&(g<=e))
        if t==.5:
            value=sig(area,flow,k,B)
            assert np.all((l[1::2]<=value)&(value<=u[1::2]))
    assert np.allclose(sig(A,Q,k,B)[1:],now[:-1],rtol=0,atol=1e-12)

def measure(c,b):
    k,B=float(c['K']),float(c['B'])
    raw=None
    row=dict(case=c['id'],b=b)
    times=[]
    for j in range(3):
        t=clock();a=readtrace(c,b);times.append(1000*(clock()-t))
        if raw is not None:assert np.array_equal(raw,a)
        raw=a
    validate(raw,k,B)
    row.update(steps=len(raw),common_ms=np.median(times))
    modes=['base','band','full']
    answers={}
    logs=[]
    for mode in modes:
        l,u,p,q=prepare(raw,k,B,mode)
        m,M=answers[mode]=spectrum(l,u,p,q)
        assert (m,M)==spectrum(l[::-1],u[::-1],q[::-1],p[::-1])
        if mode=='band':row['selected']=len(p)-len(raw)
        row[mode+'_min']=m;row[mode+'_max']=M
    assert row['base_min']<=row['band_min']<=row['full_min']<=row['full_max']<=row['band_max']<=row['base_max']
    for j,order in enumerate(itertools.permutations(modes)):
        log=dict(case=c['id'],b=b,round=j,order='/'.join(order),common_ms=times[j] if j<3 else '')
        for mode in order:
            t=clock();z=spectrum(*prepare(raw,k,B,mode));log[mode+'_ms']=1000*(clock()-t)
            assert z==answers[mode]
        logs.append(log)
    for mode in modes:row[mode+'_ms']=np.median([z[mode+'_ms'] for z in logs])
    return row,logs

if __name__=='__main__':
    rows=[];logs=[]
    Path('runtime.txt').write_text(str((platform.platform(),sys.version,np.__version__,subprocess.check_output(['c++','--version'],text=True))))
    for b in [12,10]:
        for c in inputs():
            row,log=measure(c,b)
            rows.append(row);logs.extend(log)
            if len(rows)%4==0:
                save('results',rows);save('timings',logs)
