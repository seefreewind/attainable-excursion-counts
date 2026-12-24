from controls import readtrace,prepare,sig,csv,np,validate,exact_spectrum

def inputs():
    with open('../phase111/local.csv') as f:
        for c in csv.DictReader(f):
            if c['id'] not in ('L15','L16'):continue
            raw=readtrace(c,10)
            k,B=float(c['K']),float(c['B'])
            validate(raw,k,B)
            v,_,p,q=prepare(raw,k,B,'full')
            A,Q,ba,bq,ca,cq=raw[:,:6].T
            v[:-1:2]=sig(A,Q,k,B)
            v[1::2]=sig(A+.375*ba+.125*ca,Q+.375*bq+.125*cq,k,B)
            v[-1]=raw[-1,-1]
            yield c['id'],v,p,q

from fractions import Fraction as F
from itertools import groupby

def runs(v,p,q,a):
    # Each gap contributes at most one symbol. Work on exact binary inputs.
    letters=[]
    for i,(x,y,r,s) in enumerate(zip(v,v[1:],p,q)):
        assert -s<=y-x<=r
        if r+s:
            t=(y-x+s)/(r+s)
            top=x+r*t
            bottom=x-s*(1-t)
        else:
            t=F(0)
            top=bottom=x
        if top>=a and bottom< -a:raise ValueError('two symbols possible')
        if top>=a:letters.append(('H',top,i,t))
        elif bottom< -a:letters.append(('R',-bottom,i,1-t))
    return [max(g,key=lambda z:z[1]) for _,g in groupby(letters,key=lambda z:z[0])]

def write(name,rows):
    with open(name+'.csv','w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0])
        w.writeheader();w.writerows(rows)

def main():
    turns=[];summary=[];arrays={}
    a=F(.005)
    for case,x,r,s in inputs():
        arrays[case]=np.stack([x[:-1],x[1:],r,s])
        v,p,q=([F(float(z)) for z in arr] for arr in (x,r,s))
        m,M=exact_spectrum(x,x,r,s)
        word=runs(v,p,q,a)
        if word[0][0]=='R':word=word[1:]
        if word[-1][0]=='R':word.pop()
        assert m==1 and len(word)==2*M-1
        critical=min(z[1] for z in word)
        closed=all(z[1]>critical for z in word if z[0]=='R')
        assert (exact_spectrum(x,x,r,s,critical)[1]==M)==closed
        # For these records the initial high and first reset already occur at samples.
        assert v[0]>=critical and min(v[:word[2][2]+1])< -critical
        for k in range(1,M+1):
            for sign,size,i,t in word[2:2*k-1:2]:
                assert sign=="H" and 0<t<1
                turns.append(dict(case=case,count=k,kind=sign,gap=i,time=t,value=size if sign=='H' else -size))
            summary.append(dict(case=case,count=k,turns=k-1,max_count_critical=critical,inclusive=int(closed),
                                relative_pct=f'{float(100*(critical/a-1)):.8f}'))
    np.savez_compressed('samples.npz',**arrays)
    write('turns',turns);write('paths',summary)

if __name__=='__main__':main()
