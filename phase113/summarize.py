from benchmark import csv,np,save
def summarize():
    rows=list(csv.DictReader(open('results.csv')))
    assert len(rows)==384
    out=[]
    for b in ['12','10','all']:
        for g in ['RP','L','RPL']:
            z=[r for r in rows if r['case'][0] in g and (r['b']==b or b=='all')]
            def total(name):return sum(float(x[name+'_ms']) for x in z)
            a,e,o=map(total,['adaptive','reference','legacy'])
            ratios=[float(x['ratio']) for x in z]
            w=dict(b=b,group=g,rows=len(z),first=sum(x['path']=='96' for x in z),
                second=sum(x['path'].endswith('116') for x in z),fraction=sum(x['path'].endswith('rational') for x in z),
                adaptive_ms=a,reference_ms=e,legacy_ms=o,aggregate=e/a,median=np.median(ratios),minimum=min(ratios),
                legacy_ratio=o/a)
            out.append(w)
            print(*(round(v,3) if isinstance(v,float) else v for v in w.values()))
    save('summary',out)
if __name__=='__main__':summarize()
