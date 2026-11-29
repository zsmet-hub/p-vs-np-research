"""Verify defect histograms of oppositely signed read-twice cycle blocks."""
from collections import Counter
from itertools import combinations
from math import comb

from signed_read_twice_optimal_rank import matrix_defect, solve


def clauses_of(n, edges):
    clauses=[[] for _ in range(n)]
    for j,(u,v) in enumerate(edges,1):
        clauses[u].append(j)
        clauses[v].append(-j)
    return clauses


def independent_enumerator(n, edges, degree_weighted):
    deg=[0]*n
    edge_masks=[]
    for u,v in edges:
        edge_masks.append((1<<u)|(1<<v))
        deg[u]+=1
        deg[v]+=1
    out=Counter()
    for s in range(1<<n):
        if any(s&e==e for e in edge_masks):
            continue
        weight=(1 << (len(edges)-sum(d for v,d in enumerate(deg) if s>>v&1))) if degree_weighted else 1
        out[s.bit_count()]+=weight
    return out


def weighted_moments(hist, n):
    return Counter({j:sum(c*comb(v,j) for v,c in hist.items() if v>=j)
                    for j in range(n+1)})


def scan(n, edges, check_rank=False):
    m=len(edges)
    c=clauses_of(n,edges)
    hist=Counter()
    for x in range(1<<m):
        received=0
        for i,(u,v) in enumerate(edges):
            received |= 1 << (u if x>>i&1 else v)
        d=n-received.bit_count()
        if check_rank:
            assert matrix_defect(c,x)==d
        hist[d]+=1
    assert independent_enumerator(n,edges,True)==weighted_moments(hist,n)
    return hist


def invert_regular(hist,n,m,d):
    out=Counter()
    for j,s in weighted_moments(hist,n).items():
        if not s:
            continue
        assert m>=d*j
        out[j],res=divmod(s,1<<(m-d*j))
        assert not res
    return out


def main():
    tested,assignments=0,0
    for n in range(5):
        pairs=tuple(combinations(range(n),2))
        for g in range(1<<len(pairs)):
            edges=[e for i,e in enumerate(pairs) if g>>i&1]
            scan(n,edges,True)
            tested+=1
            assignments+=1<<len(edges)
    examples=[(4,list(combinations(range(4),2))),
              (6,[(u,v) for u in range(3) for v in range(3,6)]),
              (8,[(u,u^(1<<i)) for u in range(8) for i in range(3) if not u>>i&1])]
    for n,edges in examples:
        hist=scan(n,edges,True)
        assert invert_regular(hist,n,len(edges),3)==independent_enumerator(n,edges,False)
        d,w=solve(len(edges),clauses_of(n,edges))
        assert d==matrix_defect(clauses_of(n,edges),w)==0
        print(n,"vertices",dict(sorted(hist.items())))
    print(tested,"exhaustive small graphs and",assignments,"small orientation checks plus three cubic controls")


if __name__=="__main__":
    main()

