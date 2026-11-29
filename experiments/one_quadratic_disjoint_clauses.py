"""Validate the count relation and graph separation on tiny subcubic graphs."""
from itertools import combinations,product
from collections import Counter
from time import perf_counter
from random import Random

def audit(n,edges,stats):
    m=len(edges);u=2*m
    coeff=[v for e in edges for v in e]
    independent=sum(not any((x>>v)&(x>>w)&1 for v,w in edges) for x in range(1<<n))
    base=0; cnt=0; compressed=0; hist=Counter()
    for copies in product((0,1,2),repeat=m):
        y=sum(p<<(2*i) for i,p in enumerate(copies))
        for x in range(1<<n):
            mask=y^sum(((x>>v)&1)<<j for j,v in enumerate(coeff))
            hist[mask]+=1;base+=1
    if m<=3:
        for s,freq in hist.items():
            for lam in range(1<<u):
                cnt+=freq*((s&lam).bit_count()%2==0)
                stats['raw_multiplier_evaluations']+=1
    else:
        for s,freq in hist.items():cnt+=freq*((1<<u) if s==0 else 1<<(u-1))
    assert base==3**m*(1<<n)
    assert 2*cnt==(1<<u)*(base+independent)
    assert hist[0]==independent
    stats['base_pairs']+=base;stats['graphs']+=1

def main():
    start=perf_counter();stats=Counter();rng=Random(720181)
    for n in range(5):
        es=list(combinations(range(n),2))
        for mask in range(1<<len(es)):audit(n,[e for i,e in enumerate(es) if mask>>i&1],stats)
    for _ in range(80):
        n=rng.randrange(5,8);es=list(combinations(range(n),2));rng.shuffle(es)
        deg=[0]*n;E=[]
        for v,w in es:
            if len(E)>=5:break
            if deg[v]<3 and deg[w]<3 and rng.randrange(2):
                E.append((v,w));deg[v]+=1;deg[w]+=1
        audit(n,E,stats)
    print(dict(stats),'elapsed_seconds',round(perf_counter()-start,3))
if __name__=='__main__':main()
