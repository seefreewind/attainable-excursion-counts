import csv,subprocess
from pathlib import Path
import numpy as np

def counts(lo,hi,a=.005):
    # state = has this component already reached the upper level?
    masks=(lo < -a).astype(int)+2*((hi>=-a)&(lo<a))+4*(hi>=a)
    dp={False:(0,0)}
    for j in np.flatnonzero(np.r_[True,(masks[1:]!=masks[:-1]) | (masks[1:]==7)]):
        m=masks[j]
        nxt={}
        for old,(p,q) in dp.items():
            for flag,state,inc in [(1,False,0),(2,old,0),(4,True,int(not old))]:
                if flag&m:
                    x,y=nxt.get(state,(np.inf,-1))
                    nxt[state]=(min(x,p+inc),max(y,q+inc))
        dp=nxt
    return min(x for x,y in dp.values()),max(y for x,y in dp.values())

def save(name,rows):
    with open(name+'.csv','w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)

def main():
    rows=[];events=[]
    for name in ['cases','stress_cases','historical']:
        for c in csv.DictReader(open(name+'.csv')):
            text=' '.join(['32','F',*list(c.values())[1:],'8','1','.38','1'])
            p=subprocess.run(['./run'],cwd='tmp',input=text,text=True,capture_output=True)
            if p.returncode:raise RuntimeError((c,p.stderr[-250:]))
            t,b,x,y,e,L,H,D,F=np.fromfile('tmp/steps.bin').reshape(-1,9).T
            assert b[-1]==3*int(c['T']) and np.array_equal(b[:-1],t[1:])
            assert np.array_equal(x[1:],y[:-1]) and np.all(b>t)
            exact=np.r_[x[0],y]
            assert np.all(exact!=0) and np.isfinite(exact).all()
            n,check=counts(exact,exact)
            assert n==check
            rev=x*y<0
            assert rev.sum()==p.stderr.count('E ')
            for mode,l,h in [('C',L,H),('P',D,F),('Euler',e,e)]:
                miss=(l>y)|(h<y)
                assert np.all(np.isfinite(l+h)) and np.all(l<=h)
                if mode!='Euler':assert not miss.any(),(c,mode,miss.sum())
                up=l>x;down=h<x
                bad=(up&(y<=x))|(down&(y>=x))
                certain=((x>0)&(h<0))|((x<0)&(l>0))
                uncertain=(l<=0)&(h>=0)
                low,high=counts(np.r_[x[0],l],np.r_[x[0],h])
                if mode!='Euler':assert low<=n<=high
                def root(i,z):return t[i]+(b[i]-t[i])*x[i]/(x[i]-z[i])
                widths=[]
                for i in np.flatnonzero(rev|certain|uncertain):
                    left=right=''
                    if certain[i]:
                        left,right=sorted([root(i,l),root(i,h)])
                        widths.append(right-left)
                    events.append(dict(case=c['id'],mode=mode,step=i,t=t[i],end=b[i],start=x[i],
                        lower=l[i],upper=h[i],observed=y[i],actual=root(i,y) if rev[i] else '',
                        earliest=left,latest=right))
                # Additional diagnostics, applied after locking the primary run.
                a=.005
                ambiguous=((l<a)&(h>=a))|((l< -a)&(h>=-a))
                near=(abs(x)<=a)
                rows.append(dict(case=c['id'],mode=mode,steps=len(t),direction=(up|down).sum(),
                    near=near.sum(),near_dir=((up|down)&near).sum(),
                    near_wrong=(bad&near).sum(),ambiguous=ambiguous.sum(),wrong=bad.sum(),undecided=uncertain.sum(),events=rev.sum(),hits=(certain&rev).sum(),
                    false=(certain&~rev).sum(),clusters=n,least=low,most=high,
                    max_window=max(widths,default=0),max_width=max(h-l),min_margin=min(np.minimum(y-l,h-y)),
                    mass=float(p.stderr.splitlines()[-1].split()[2])))
    save('results',rows);save('events',events)
    for group in 'VWS':
        for mode in ['C','P','Euler']:
            r=[z for z in rows if z['case'][0]==group and z['mode']==mode]
            print(group,mode,*[sum(z[k] for z in r) for k in
                'steps direction wrong undecided events hits false clusters'.split()],
                sum(z['least']==z['most']==z['clusters'] for z in r),
                max(z['max_window'] for z in r),min(z['min_margin'] for z in r))
if __name__=='__main__':main()
