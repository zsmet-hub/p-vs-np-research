"""Check affine clause span cuts against cycle-matroid ranks of graph cones."""
from itertools import combinations
from random import Random
from time import perf_counter
from affine_unsat_receipt import Frame
def main():
    start=perf_counter();rng=Random(48332);graphs=cuts=0
    for n in range(1,9):
        opts=list(combinations(range(n),2))
        for trial in range(40):
            cone=[(i,n) for i in range(n)]+[e for e in opts if rng.randrange(2)]
            vecs=[((1<<u)^(1<<v))&((1<<n)-1) for u,v in cone]
            def rk(edges):
                p=list(range(n+1))
                def root(i):
                    while i!=p[i]:i=p[i]
                    return i
                r=0
                for i in edges:
                    u,v=cone[i];u,v=root(u),root(v)
                    if u!=v:p[u]=v;r+=1
                return r
            def br(edges):
                return len(Frame(x for i in edges for x in [vecs[i],vecs[i]<<n]))
            universe=list(range(len(cone)))
            for k in range(32):
                L=[i for i in universe if rng.randrange(2)]
                R=[i for i in universe if i not in L]
                assert br(L)+br(R)-2*n==2*(rk(L)+rk(R)-n)
                cuts+=1
            graphs+=1
    print('graphs',graphs,'cuts',cuts,'elapsed_seconds',round(perf_counter()-start,3))
if __name__=='__main__':main()
