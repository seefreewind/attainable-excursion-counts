import csv,numpy as np
from pathlib import Path
p=Path(__file__).resolve().parent
def design():
    for block in (1,2):
        rng=np.random.default_rng(111000+block)
        bounds=[(.49,.53),(1.65,1.73),(1.26,1.34),(.995,1.045),(.90,1.),(.755,.82),(.24,.40),(1.32,1.64)]
        x=np.array([l+(u-l)*(rng.permutation(12)+rng.random(12))/12 for l,u in bounds]).T.round(6)
        for j,(row,t) in enumerate(zip(x,rng.permutation(np.arange(9,21)))):
            yield [f'R{block}{j+1:02}',*row[:6],t,*row[6:]]
if __name__=='__main__':
    with open('cases.csv','w') as f:
        w=csv.writer(f);w.writerow('id A Q K B Kr Br T amp release'.split());w.writerows(design())

    rng=np.random.default_rng(111003)
    center=np.array([.515799,1.658749,1.312369,1.00291,.988612,.781128,.341213])
    with open('stress_cases.csv','w') as f:
        w=csv.writer(f);w.writerow('id A Q K B Kr Br T amp release'.split())
        for i in range(8):
            x=(center*rng.uniform(.998,1.002,7)).round(7)
            w.writerow([f'P{i+1}',*x[:6],11,x[-1],round(.44+.02*(i+rng.random()),7)])
    rng=np.random.default_rng(111004)
    with open('local.csv','w') as f:
        w=csv.writer(f);w.writerow('id A Q K B Kr Br T amp release'.split())
        for i in range(16):
            w.writerow([f'L{i+1}',*center[:6],11,center[-1],.55544+.00022*(i+rng.random())/16])
